#include "short_reads.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <future>
#include <map>
#include <mutex>
#include <thread>

#include "cnv_api.h"
#include "dbo.h"
#include "pair_deletions.h"
#include "small_deletions.h"
#include "util.h"

namespace lsv {

namespace {

int64_t cnv_bins(int64_t length, int bin) { return length / bin + 1 + (length % bin ? 1 : 0); }

// per-bin haplotype depth for the native CNV / read-pair callers (analysed contigs only)
void hap_depth_input(const Genome &genome, const ScanData &data, int bin, CnvInput &in) {
    in.depth.clear();
    in.offsets.assign(1, 0);
    in.names.clear();
    in.bin_size = bin;
    for (int t : data.scanned_tids) {
        const ContigBins &b = data.bins.at(t);
        int64_t nh = b.n_hap();
        int64_t n = std::min(cnv_bins(genome.lengths[t], bin), nh);
        const int32_t *row[6];
        for (int r = 0; r < 6; ++r) row[r] = b.hap_row(r);
        for (int64_t i = 0; i < n; ++i) {
            double h[6];
            for (int r = 0; r < 6; ++r) h[r] = (double)row[r][i] / bin;
            double h0hi = h[0], h0t = h[0] + h[1], h1hi = h[2], h1t = h[2] + h[3], h2hi = h[4], h2t = h[4] + h[5];
            double v[8] = {h1hi + h2hi + h0hi, h1t + h2t + h0t, h1hi, h1t, h2hi, h2t, h0hi, h0t};
            for (double x : v) in.depth.push_back((float)np_round(x, 2));
        }
        in.offsets.push_back(in.offsets.back() + n);
        in.names.push_back(genome.names[t]);
    }
}

void gap_array(const Config &cfg, const Genome &genome, const Hubs *hubs, CnvInput &in) {
    std::map<std::string, int> idx;
    for (size_t i = 0; i < in.names.size(); ++i) idx[in.names[i]] = (int)i;
    std::vector<std::array<int64_t, 3>> rows;
    if (!cfg.gap_region_bed.empty())
        for (const auto &r : read_bed(cfg.gap_region_bed)) {
            auto it = idx.find(std::get<0>(r));
            if (it != idx.end()) rows.push_back({it->second, std::get<1>(r), std::get<2>(r)});
        }
    if (hubs)
        for (const auto &kv : hubs->regions) {
            auto it = idx.find(genome.names[kv.first]);
            if (it == idx.end()) continue;
            for (const auto &r : kv.second) rows.push_back({it->second, r.first, r.second});
        }
    std::sort(rows.begin(), rows.end());
    std::vector<std::array<int64_t, 3>> merged;
    for (const auto &r : rows) {   // merge overlaps (the CNV caller sums depth over gap bins)
        if (!merged.empty() && merged.back()[0] == r[0] && r[1] <= merged.back()[2])
            merged.back()[2] = std::max(merged.back()[2], r[2]);
        else
            merged.push_back(r);
    }
    in.gaps.clear();
    for (const auto &r : merged)
        for (int k = 0; k < 3; ++k) in.gaps.push_back((int32_t)r[k]);
}

std::vector<SVCall> drop_hub_calls(const std::vector<SVCall> &calls, const Genome &genome, const Hubs *hubs,
                                   int64_t &n_drop) {
    n_drop = 0;
    if (!hubs || !hubs->n()) return calls;
    std::vector<SVCall> keep;
    for (const auto &c : calls) {
        if (in_hub(*hubs, genome.name2tid, c.chrm1, c.pos1) || in_hub(*hubs, genome.name2tid, c.chrm2, c.pos2)) ++n_drop;
        else keep.push_back(c);
    }
    return keep;
}

std::vector<CnvFrag> cnv_frag_array(const ScanData &data) {
    std::map<int, int> lut;
    for (size_t i = 0; i < data.scanned_tids.size(); ++i) lut[data.scanned_tids[i]] = (int)i;
    std::vector<CnvFrag> out(data.frags.size());
    for (int64_t i = 0; i < data.frags.size(); ++i) {
        const FragRec &f = data.frags[i];
        auto it = lut.find(f.tid);
        out[i] = CnvFrag{it == lut.end() ? -1 : it->second, f.start, f.end, f.hp0, f.hp1, f.hp2, f.num_reads, f.num_good};
    }
    return out;
}

int64_t support_of(const SVCall &c) {
    for (const auto &kv : split(c.aux_info, ';'))
        if (starts_with(kv, "DEPTH=")) return std::stoll(kv.substr(6));
    return (int64_t)c.score;
}

int64_t pyfloordiv(int64_t a, int64_t b) {
    int64_t q = a / b;
    return (a % b != 0 && ((a < 0) != (b < 0))) ? q - 1 : q;
}

// greedy de-duplication of small-indel calls from several sources (short_reads.dedupe_by_support)
std::vector<SVCall> dedupe_by_support(const std::vector<std::vector<SVCall>> &groups, double ovl_frac = 0.5,
                                      int64_t ins_dist = 100, double ins_size_frac = 0.5) {
    std::vector<SVCall> kept;
    std::map<std::tuple<std::string, std::string, int64_t>, std::vector<SVCall>> index;
    for (const auto &calls : groups) {
        std::vector<SVCall> s = calls;
        std::stable_sort(s.begin(), s.end(), [](const SVCall &a, const SVCall &b) {
            int64_t sa = support_of(a), sb = support_of(b);
            if (sa != sb) return sa > sb;
            if (a.key1() != b.key1()) return a.key1() < b.key1();
            return a.key2() < b.key2();
        });
        for (const auto &c : s) {
            int64_t b = pyfloordiv(c.pos1, 1000);
            int64_t span = 1 + pyfloordiv(std::max<int64_t>(c.size(), 0), 1000);
            bool dup = false;
            for (int64_t bb = b - span - 1; bb < b + span + 2 && !dup; ++bb) {
                auto it = index.find(std::make_tuple(c.chrm1, c.sv_type, bb));
                if (it == index.end()) continue;
                for (const auto &k : it->second) {
                    if (c.sv_type == "INS") {
                        if (std::llabs(k.pos1 - c.pos1) <= ins_dist &&
                            std::min(k.sv_size, c.sv_size) >= ins_size_frac * std::max(k.sv_size, c.sv_size))
                            dup = true;
                    } else {
                        int64_t ov = std::min(k.pos2, c.pos2) - std::max(k.pos1, c.pos1);
                        if (ov >= ovl_frac * std::max<int64_t>({k.size(), c.size(), 1})) dup = true;
                    }
                    if (dup) break;
                }
            }
            if (!dup) {
                kept.push_back(c);
                index[std::make_tuple(c.chrm1, c.sv_type, b)].push_back(c);
            }
        }
    }
    return kept;
}

void write_insertions(const Genome &genome, const std::vector<SVCall> &asm_all, const std::vector<SVCall> &split_all,
                      const std::string &mate_ins_bedpe, const Hubs *hubs, const std::string &out_ins) {
    if (out_ins.empty()) return;
    std::vector<SVCall> a, s;
    for (const auto &c : asm_all)
        if (c.sv_type == "INS") a.push_back(c);
    for (const auto &c : split_all)
        if (c.sv_type == "INS") s.push_back(c);
    std::vector<SVCall> ins = dedupe_by_support({a, s});
    if (!mate_ins_bedpe.empty()) {
        // mate-based calls only where no sequence-resolved (assembly / split-read) insertion lies within 500 bp
        std::map<std::string, std::vector<int64_t>> have;
        for (const auto &c : ins) have[c.chrm1].push_back(c.pos1);
        for (auto &kv : have) std::sort(kv.second.begin(), kv.second.end());
        for (const auto &c : parse_sv_bedpe(mate_ins_bedpe, genome.name2tid)) {
            auto it = have.find(c.chrm1);
            if (it != have.end()) {
                const auto &v = it->second;
                auto j = std::lower_bound(v.begin(), v.end(), c.pos1 - 500);
                if (j != v.end() && *j <= c.pos1 + 500) continue;
            }
            ins.push_back(c);
        }
    }
    int64_t n_hub = 0;
    ins = drop_hub_calls(ins, genome, hubs, n_hub);
    if (n_hub) LOG_INFO("%lld small-insertion call(s) inside hub regions removed", (long long)n_hub);
    std::stable_sort(ins.begin(), ins.end(), [](const SVCall &x, const SVCall &y) {
        return x.key1() != y.key1() ? x.key1() < y.key1() : x.sv_size < y.sv_size;
    });
    OutFile f(out_ins);
    int64_t na = 0, ns = 0, nm = 0;
    for (const auto &c : ins) {
        f.write(c.output_bedpe_line() + "\n");
        na += c.aux_info.find("local_assembly") != std::string::npos;
        ns += c.aux_info.find("split_reads") != std::string::npos;
        nm += c.aux_info.find("mate_insertion") != std::string::npos;
    }
    f.close();
    LOG_INFO("small insertions: %zu (local assembly %lld, split reads %lld, mates %lld)", ins.size(), (long long)na,
             (long long)ns, (long long)nm);
}

}  // namespace

std::string cluster_weird_reads(const Genome &genome, const ScanData &data, BarcodeNamer &bcd_names, int max_distance,
                                int min_supp, int max_supp, int min_sv_length, int n_threads) {
    std::vector<const WeirdPairRec *> wp;
    for (const auto &r : data.weird_pairs) {
        int64_t inner = (int64_t)r.start2 - r.end1;
        if (inner <= 45000 && inner >= min_sv_length - 200) wp.push_back(&r);
    }
    if (wp.empty()) return "";
    // per-contig blocks (contiguous: weird pairs are concatenated contig by contig); clusters of different contigs
    // never connect, and components ordered by lowest member concatenate to the whole-array result
    std::vector<std::pair<size_t, size_t>> blocks;
    for (size_t i = 0; i < wp.size();) {
        size_t j = i;
        while (j < wp.size() && wp[j]->tid == wp[i]->tid) ++j;
        blocks.emplace_back(i, j);
        i = j;
    }
    std::vector<std::vector<int64_t>> members(blocks.size()), bounds(blocks.size());
    std::atomic<size_t> next(0);
    auto body = [&] {
        for (;;) {
            size_t k = next.fetch_add(1);
            if (k >= blocks.size()) return;
            std::vector<int64_t> x, y;
            for (size_t i = blocks[k].first; i < blocks[k].second; ++i) {
                x.push_back((int64_t)wp[i]->tid * 10000000000LL + wp[i]->end1);
                y.push_back((int64_t)wp[i]->tid * 10000000000LL + wp[i]->start2);
            }
            cluster_points(x, y, max_distance, max_supp, members[k], bounds[k]);
        }
    };
    int nt = std::max(1, std::min<int>(n_threads, (int)blocks.size()));
    std::vector<std::thread> th;
    for (int w = 1; w < nt; ++w) th.emplace_back(body);
    body();
    for (auto &t : th) t.join();
    std::string lines;
    for (size_t k = 0; k < blocks.size(); ++k) {
        size_t off = blocks[k].first;
        const auto &mb = members[k];
        const auto &bd = bounds[k];
        for (size_t c = 0; c + 1 < bd.size(); ++c) {
            int64_t a = bd[c], b = bd[c + 1], num = b - a;
            if (num < min_supp || num > max_supp) continue;
            int64_t s1 = 0, s2 = 0, hc[3] = {0, 0, 0};
            for (int64_t m = a; m < b; ++m) {
                const WeirdPairRec &r = *wp[off + mb[m]];
                s1 += r.end1;
                s2 += r.start2;
                hc[std::min(std::max(r.hp, 0), 2)]++;
            }
            int64_t ms = (int64_t)(0.5 + (double)s1 / num), me = (int64_t)(0.5 + (double)s2 / num);
            const WeirdPairRec &first = *wp[off + mb[a]];
            const std::string &chrom = genome.names[first.tid];
            std::string info = "SVTYPE=DEL";
            for (int64_t m = a; m < b; ++m) {
                const WeirdPairRec &r = *wp[off + mb[m]];
                info += fmt(";%d|%d|%d|%d|", r.tid, r.end1, r.start2, r.start2 - r.end1) + bcd_names(r.bcd) +
                        fmt("|%016llx|%d", (unsigned long long)r.qhash, r.hp);
            }
            lines += fmt("%s\t%lld\t%lld\t%s\t%lld\t%lld\tDEL\t%s\t%lld\t%lld\t%lld\t%lld\t%lld\t", chrom.c_str(),
                         (long long)ms, (long long)(ms + 1), chrom.c_str(), (long long)me, (long long)(me + 1),
                         num >= 5 ? "PASS" : "LowQual", (long long)(me - ms), (long long)num, (long long)hc[0],
                         (long long)hc[1], (long long)hc[2]) + info + "\n";
        }
    }
    return lines;
}

void detect_small_deletions_and_cnv(const Config &cfg, const Genome &genome, const ScanData &data,
                                    BarcodeNamer &bcd_names, const std::string &assembly_bedpe,
                                    const std::string &out_small, const std::string &out_cnv,
                                    const std::string &keep_cluster_file, const std::string &split_bedpe,
                                    const std::string &out_ins, const Hubs *hubs, HapDepth *hap_depth,
                                    const std::string &mate_ins_bedpe, const std::string &split_del_candidates) {
    if (!(cfg.unified_deletions && cfg.use_haplotypes && hap_depth))
        throw InputError("LinkedSV 2.0 validates small deletions with per-haplotype depth only (unified validation)");
    CnvInput in;
    hap_depth_input(genome, data, cfg.depth_bin, in);
    gap_array(cfg, genome, hubs, in);
    int64_t max_bins = cfg.memory_mb > 0 ? (int64_t)(cfg.memory_mb * 1e6 / 8 / 130) : 0;
    // CNV segmentation and then the read-pair caller run in a background thread (as LinkedSV 1.4) while the
    // discordant pairs are clustered and the pair-clip deletions are called here
    std::string clusters;
    std::vector<CnvFrag> frags;
    std::promise<std::string> clusters_ready;
    auto bg = std::async(std::launch::async, [&]() {
        std::string cnv = cnv_detection_run(in, 40.0, 200.0, 500000, std::max(1, cfg.n_thread), max_bins);
        std::string cl = clusters_ready.get_future().get();
        std::string pe = small_deletion_run(in, frags, cl);
        return std::make_pair(cnv, pe);
    });
    try {
        clusters = cluster_weird_reads(genome, data, bcd_names, 300, 2, 1000, 1000, cfg.n_thread);
        if (!keep_cluster_file.empty()) {
            OutFile f(keep_cluster_file);
            f.write(clusters);
            f.close();
        }
        frags = cnv_frag_array(data);
    } catch (...) {
        clusters_ready.set_value("");
        bg.wait();
        throw;
    }
    clusters_ready.set_value(clusters);
    std::vector<SVCall> pc_del;
    PairClipSummary pcs;
    if (cfg.pair_clip) {
        // every discordant pair that passed the cutoff (inner >= 100 bp), clustered separately from the >= 800 bp
        // clusters of the 1.0.1 caller above; every clip-refined candidate (>= 2 barcodes): validate() decides
        std::string mid = cluster_weird_reads(genome, data, bcd_names, 300, 2, 1000, 300, cfg.n_thread);
        std::string pc_text = call_pair_clip_deletions(cfg.bam, genome, mid, 2, 1e9, cfg.ref, cfg.foldback_filter, 0.0,
                                                       cfg.n_thread, pcs);
        pc_del = parse_sv_bedpe(pc_text, genome.name2tid);
    }
    auto res = bg.get();
    {
        OutFile f(out_cnv);
        f.write(res.first);
        f.close();
    }
    LOG_INFO("large CNV calls: %lld", (long long)std::count(res.first.begin(), res.first.end(), '\n'));
    std::vector<SVCall> pe_calls = parse_sv_bedpe(res.second, genome.name2tid);
    if (cfg.pair_clip)
        LOG_INFO("pair-clip deletions: %lld (%lld clusters with enough barcodes, %lld without clipped breakpoints, %lld "
                 "rejected by depth, %lld by haplotype depth; %lld from few barcodes with a clear haplotype genotype; %lld "
                 "fold-back clips ignored)", (long long)pcs.deletions, (long long)pcs.candidates,
                 (long long)pcs.no_clipped_breakpoints, (long long)pcs.depth_rejected, (long long)pcs.haplotype_rejected,
                 (long long)pcs.few_barcodes_haplotype, (long long)pcs.foldback_clips_ignored);
    std::vector<SVCall> asm_all = parse_sv_bedpe(assembly_bedpe, genome.name2tid);
    std::vector<SVCall> split_all = parse_sv_bedpe(split_bedpe, genome.name2tid);
    std::vector<Candidate> cands;
    for (const auto &c : asm_all)
        if (c.sv_type == "DEL") cands.push_back({c.chrm1, c.pos1, c.pos2, "asm", c, {}});
    for (const auto &c : parse_sv_bedpe(split_del_candidates, genome.name2tid))
        cands.push_back({c.chrm1, c.pos1, c.pos2, "split", c,
                         {{"sp_reads", info_int(c.aux_info, "READS")}, {"sp_barcodes", info_int(c.aux_info, "BARCODES")}}});
    for (const auto &c : pc_del)
        cands.push_back({c.chrm1, c.pos1, c.pos2, "pc", c,
                         {{"pc_barcodes", info_int(c.aux_info, "BARCODES")}, {"pc_clipped", info_int(c.aux_info, "CLIPPED")}}});
    for (const auto &c : pe_calls) cands.push_back({c.chrm1, c.pos1, c.pos2, "rp", c, {}});
    ValidateSummary us;
    std::vector<SVCall> merged = validate(cands, hap_depth, us);
    std::string bs = "{";
    for (size_t k = 0; k < us.by_source.size(); ++k)
        bs += (k ? ", '" : "'") + us.by_source[k].first + "': " + std::to_string(us.by_source[k].second);
    bs += "}";
    LOG_INFO("small deletions (unified validation): %lld candidates from assembly / split reads / pair-clip / read pairs "
             "in %lld events, %lld called (%lld without read loss on either haplotype removed); by source: %s",
             (long long)us.candidates, (long long)us.events, (long long)us.called, (long long)us.no_haplotype_loss,
             bs.c_str());
    int64_t n_hub = 0;
    merged = drop_hub_calls(merged, genome, hubs, n_hub);
    if (n_hub) LOG_INFO("%lld small-deletion call(s) inside hub regions removed", (long long)n_hub);
    std::stable_sort(merged.begin(), merged.end(), [](const SVCall &a, const SVCall &b) {
        return a.key1() != b.key1() ? a.key1() < b.key1() : a.key2() < b.key2();
    });
    OutFile f(out_small);
    for (const auto &c : merged) f.write(c.output_bedpe_line() + "\n");
    f.close();
    LOG_INFO("small deletions: %zu", merged.size());
    write_insertions(genome, asm_all, split_all, mate_ins_bedpe, hubs, out_ins);
}

}  // namespace lsv
