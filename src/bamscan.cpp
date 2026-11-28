#include "bamscan.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <limits>
#include <mutex>
#include <thread>

#include "util.h"

namespace lsv {

namespace {

const int64_t SCAN_MB_BASE = 400;            // per-contig scan memory estimate: base + bytes per mapped read
const double SCAN_BYTES_PER_READ = 12;
const int64_t MAIN_RESERVE_MB = 2500;        // kept for the main process while contigs are scanned

ScanParams scan_params(const Config &cfg) {
    ScanParams p;
    auto mg = cfg.fragment_min_mapq_and_good();
    p.frag_min_mapq = mg.first;
    p.frag_min_good = mg.second;
    p.depth_bin = cfg.depth_bin;
    p.depth_min_mapq = cfg.min_mapq;
    p.twin_shift = cfg.dbo_bin_size;
    p.twin_win = cfg.twin_win_size() - cfg.twin_win_size() % cfg.dbo_bin_size;
    p.twin_min_mapq = cfg.min_mapq;
    p.foldback_filter = cfg.foldback_filter ? 1 : 0;
    return p;
}

// calculate_distribution_from_count_vector (tk.cpp): q[j] = smallest index whose cumulative fraction >= j/1000
std::vector<double> quantiles_from_counts(const std::vector<int64_t> &counts) {
    std::vector<double> q(1001, std::numeric_limits<double>::lowest());
    double total = 0;
    for (auto c : counts) total += (double)c;   // integer-valued: exact in any summation order
    if (total <= 0) return q;
    std::vector<double> frac(counts.size());
    double cs = 0;
    for (size_t i = 0; i < counts.size(); ++i) { cs += (double)counts[i]; frac[i] = cs / total; }
    for (int j = 0; j <= 1000; ++j) {
        double b = j / 1000.0;
        size_t idx = std::lower_bound(frac.begin(), frac.end(), b) - frac.begin();
        if (idx < counts.size()) q[j] = (double)idx;
    }
    return q;
}

double scan_estimate_mb(int64_t mapped) { return SCAN_MB_BASE + SCAN_BYTES_PER_READ * mapped / 1e6; }

// run fn(i) for i in [0, n) on `workers` threads (tasks taken in order)
template <class F>
void parallel_tasks(int64_t n, int workers, F fn) {
    std::atomic<int64_t> next(0);
    std::exception_ptr err;
    std::mutex em;
    auto body = [&] {
        for (;;) {
            int64_t i = next.fetch_add(1);
            if (i >= n) return;
            try {
                fn(i);
            } catch (...) {
                std::lock_guard<std::mutex> lk(em);
                if (!err) err = std::current_exception();
                next.store(n);
                return;
            }
        }
    };
    std::vector<std::thread> th;
    for (int w = 1; w < workers; ++w) th.emplace_back(body);
    body();
    for (auto &t : th) t.join();
    if (err) std::rethrow_exception(err);
}

int is_weird_pair(const InterRec &a, const InterRec &b, int64_t cutoff) {
    bool r1a = a.flag & 0x40, r1b = b.flag & 0x40, r2a = a.flag & 0x80, r2b = b.flag & 0x80;
    bool same_read = (r1a == r1b) || (r2a == r2b);
    bool close = std::llabs((int64_t)a.start - b.end) < cutoff && std::llabs((int64_t)b.start - a.end) < cutoff;
    return (same_read || close) ? 0 : 1;
}

}  // namespace

int64_t ScanData::stat(const std::string &name) const {
    for (int i = 0; i < ST_N; ++i)
        if (name == STAT_NAMES[i]) return stats[i];
    throw std::runtime_error("unknown statistic " + name);
}

std::vector<int> target_contigs(const Config &cfg, const Genome &genome) {
    std::vector<int> tids;
    if (!cfg.contigs.empty()) {
        std::vector<std::string> missing;
        for (const auto &c : cfg.contigs)
            if (!genome.name2tid.count(c)) missing.push_back(c);
        if (!missing.empty()) throw InputError("requested contigs not in BAM header: " + join(missing, ", "));
        for (const auto &c : cfg.contigs) tids.push_back(genome.name2tid.at(c));
    } else {
        for (int t = 0; t < genome.n(); ++t) tids.push_back(t);
    }
    std::vector<int> out;
    for (int t : tids)
        if (genome.mapped[t] > 0) out.push_back(t);
    return out;
}

Cutoffs estimate_cutoffs(const Config &cfg, const Genome &genome) {
    std::vector<int> tids = target_contigs(cfg, genome);
    if (tids.empty()) throw InputError("no mapped reads found in the selected contigs");
    int64_t total_reads = 0;
    for (int t : tids) total_reads += genome.mapped[t];
    struct Region { int tid; int64_t s, e; };
    std::vector<Region> regions;
    bool sampled = total_reads > cfg.estimate_max_reads;
    if (!sampled) {
        for (int t : tids) regions.push_back({t, 0, genome.lengths[t]});
    } else {
        // evenly spaced windows over the concatenation of non-alt contigs with reads
        std::vector<int> prim;
        for (int t : tids)
            if (!genome.alt_tids.count(t)) prim.push_back(t);
        if (prim.empty()) prim = tids;
        int64_t glen = 0, reads = 0;
        for (int t : prim) { glen += genome.lengths[t]; reads += genome.mapped[t]; }
        double frac = std::min(1.0, (double)cfg.estimate_max_reads / (double)std::max<int64_t>(reads, 1));
        int64_t k = std::max<int64_t>(1, (int64_t)std::ceil(frac * (double)glen / (double)EST_WINDOW));
        double step = (double)glen / (double)k;
        std::vector<int64_t> offsets{0};
        for (int t : prim) offsets.push_back(offsets.back() + genome.lengths[t]);
        for (int64_t i = 0; i < k; ++i) {
            int64_t gpos = (int64_t)(i * step + step / 2 - EST_WINDOW / 2.0);
            int64_t ci = (int64_t)(std::upper_bound(offsets.begin(), offsets.end(), gpos) - offsets.begin()) - 1;
            ci = std::min<int64_t>(std::max<int64_t>(ci, 0), (int64_t)prim.size() - 1);
            int t = prim[ci];
            int64_t s = std::max<int64_t>(0, gpos - offsets[ci]);
            int64_t e = std::min(genome.lengths[t], s + EST_WINDOW);
            regions.push_back({t, s, e});
        }
    }
    ScanParams params = scan_params(cfg);
    params.est_length_cut = 50000;
    std::vector<int64_t> inner(MAX_INNER_SIZE + 10, 0), gaps(MAX_INNER_SIZE + 10, 0);
    int64_t n_aln = 0, n_frag = 0;
    int workers = std::max<int>(1, std::min<int64_t>(cfg.n_thread, (int64_t)regions.size()));
    if (cfg.memory_mb > 0) workers = std::max<int>(1, std::min<int64_t>(workers, cfg.memory_mb / 500));
    std::mutex m;
    parallel_tasks((int64_t)regions.size(), workers, [&](int64_t i) {
        EstimateResult r;
        estimate_region(cfg.bam, regions[i].tid, regions[i].s, regions[i].e, params, r);
        std::lock_guard<std::mutex> lk(m);
        for (size_t j = 0; j < inner.size() && j < r.inner_hist.size(); ++j) inner[j] += r.inner_hist[j];
        for (size_t j = 0; j < gaps.size() && j < r.gap_hist.size(); ++j) gaps[j] += r.gap_hist[j];
        n_aln += r.n_alignments;
        n_frag += r.n_fragments;
    });
    int64_t si = 0, sg = 0;
    for (auto x : inner) si += x;
    for (auto x : gaps) sg += x;
    if (si == 0 || sg == 0)
        throw InputError("could not estimate insert-size / gap-distance distributions: no fragments with enough "
                         "reads were found (are BX tags present? is this linked-read data?)");
    std::vector<double> qi = quantiles_from_counts(inner), qg = quantiles_from_counts(gaps);
    const std::pair<const char *, int> keys[] = {{"0.1%", 1}, {"1%", 10}, {"5%", 50}, {"10%", 100}, {"25%", 250},
                                                 {"50%", 500}, {"75%", 750}, {"90%", 900}, {"95%", 950},
                                                 {"99%", 990}, {"99.9%", 999}};
    Cutoffs cut;
    cut.inner_size_cutoff = (int64_t)(qi[990] - 2 * MAX_READ_LENGTH);
    cut.gap_distance_cutoff = (int64_t)qg[990];
    cut.inner_size_median = qi[500] - 2 * MAX_READ_LENGTH;
    for (const auto &kv : keys) {
        cut.inner_size_quantiles.emplace_back(kv.first, qi[kv.second] - 2 * MAX_READ_LENGTH);
        cut.gap_distance_quantiles.emplace_back(kv.first, qg[kv.second]);
    }
    cut.n_alignments = n_aln;
    cut.n_fragments = n_frag;
    cut.sampled = sampled;
    cut.regions = (int64_t)regions.size();
    LOG_INFO("round-1 estimate from %lld alignments in %lld region(s)%s: inner size cutoff = %lld, gap distance "
             "cutoff = %lld", (long long)n_aln, (long long)regions.size(), sampled ? " (sampled)" : "",
             (long long)cut.inner_size_cutoff, (long long)cut.gap_distance_cutoff);
    return cut;
}

namespace {

// per-contig scan results -> scratch files (as bamscan._Collector)
struct ContigInfo {
    int64_t n_frags = 0, n_gaps = 0;
    int64_t n_bin[8] = {0};
    std::vector<int64_t> lid_sorted, lid_rank;
    int64_t weird = 0, weird_pairs = 0, inter = 0, split_ev = 0, clip_sites = 0, mate_ev = 0;
};

const char *const BIN_FIELDS[8] = {"depth_high", "depth_low", "hap", "twin_w1", "twin_w2", "twin_ov", "sig_clip",
                                   "sig_del"};

struct Collector {
    const Config &cfg;
    const Cutoffs &cut;
    std::vector<int> tids;
    std::string dir;
    std::map<int, int> ci;
    std::mutex lock;
    std::map<int, ContigInfo> info;
    int64_t stats[ST_N] = {0};
    std::unordered_map<uint64_t, std::string> odd;
    int64_t peak_active = 0, dropped = 0, sa_rev = 0, n_clip = 0, n_fb = 0;

    Collector(const Config &c, const Cutoffs &k, const std::vector<int> &t, const std::string &scratch)
        : cfg(c), cut(k), tids(t), dir(scratch + "/scan") {
        make_dirs(dir);
        for (size_t i = 0; i < tids.size(); ++i) ci[tids[i]] = (int)i;
    }
    std::string prefix(int t) const { return dir + "/c" + std::to_string(ci.at(t)); }

    void add(int t, ScanResult &r) {
        std::string pre = prefix(t);
        // contig-local order (start, end, barcode); stable, as the former global lexsort
        std::vector<FragRec> &f = r.frags;
        std::stable_sort(f.begin(), f.end(), [](const FragRec &a, const FragRec &b) {
            if (a.start != b.start) return a.start < b.start;
            if (a.end != b.end) return a.end < b.end;
            return a.bcd < b.bcd;
        });
        write_records(pre + ".frags", f.data(), (int64_t)f.size());
        ContigInfo inf;
        inf.n_frags = (int64_t)f.size();
        std::vector<int64_t> srt(f.size());
        for (size_t i = 0; i < f.size(); ++i) srt[i] = (int64_t)i;
        std::stable_sort(srt.begin(), srt.end(), [&](int64_t a, int64_t b) { return f[a].local_id < f[b].local_id; });
        inf.lid_sorted.resize(f.size());
        for (size_t i = 0; i < f.size(); ++i) inf.lid_sorted[i] = f[srt[i]].local_id;
        inf.lid_rank = std::move(srt);
        write_records(pre + ".gaps", r.gaps.data(), (int64_t)r.gaps.size());
        inf.n_gaps = (int64_t)r.gaps.size();
        const std::vector<int32_t> *bins[8] = {&r.depth_high, &r.depth_low, &r.hap, &r.twin_w1, &r.twin_w2,
                                                &r.twin_ov, &r.sig_clip, &r.sig_del};
        for (int k = 0; k < 8; ++k) {
            write_records(pre + ".bin_" + BIN_FIELDS[k], bins[k]->data(), (int64_t)bins[k]->size());
            inf.n_bin[k] = (int64_t)bins[k]->size();
        }
        inf.weird = r.weird.size();
        inf.weird_pairs = r.weird_pairs.size();
        inf.inter = r.inter.size();
        inf.split_ev = r.split_ev.size();
        inf.clip_sites = r.clip_sites.size();
        inf.mate_ev = r.mate_ev.size();
        std::lock_guard<std::mutex> lk(lock);
        info[t] = std::move(inf);
        for (int i = 0; i < ST_N; ++i) stats[i] += r.stats[i];
        for (auto &kv : r.odd_barcodes) odd[kv.first] = kv.second;
        peak_active = std::max(peak_active, r.peak_active_barcodes);
        dropped += r.n_fragments_dropped;
        sa_rev += r.n_sa_cigar_reversed;
        n_clip += r.n_clip_signals;
        n_fb += r.n_foldback_clips;
    }

    template <typename T>
    void concat(int64_t ContigInfo::*kind, const char *ext, const std::string &name, Mapped<T> &out) {
        std::string path = dir + "/" + name;
        FILE *fo = std::fopen(path.c_str(), "wb");
        if (!fo) throw std::runtime_error("cannot write scratch file " + path);
        int64_t n = 0;
        std::vector<char> buf(1 << 24);
        for (int t : tids) {
            int64_t k = info[t].*kind;
            std::string src = prefix(t) + "." + ext;
            if (k) {
                FILE *fi = std::fopen(src.c_str(), "rb");
                if (!fi) throw std::runtime_error("cannot read scratch file " + src);
                size_t got;
                while ((got = std::fread(buf.data(), 1, buf.size(), fi)) > 0)
                    if (std::fwrite(buf.data(), 1, got, fo) != got) throw std::runtime_error("write error on " + path);
                std::fclose(fi);
            }
            std::remove(src.c_str());
            n += k;
        }
        if (std::fclose(fo) != 0) throw std::runtime_error("write error on " + path);
        out.open(path, n);
    }

    void finish(ScanData &d) {
        // ---- fragments: global order (tid, start, end, barcode) = contigs in tid order
        std::vector<int> by_tid = tids;
        std::sort(by_tid.begin(), by_tid.end());
        std::map<int, int64_t> base, gap_base;
        int64_t n_tot = 0, g_tot = 0;
        for (int t : tids) { gap_base[t] = g_tot; g_tot += info[t].n_gaps; }   // gap samples in contig order
        for (int t : by_tid) { base[t] = n_tot; n_tot += info[t].n_frags; }
        std::string fpath = dir + "/frags.bin";
        {
            FILE *fo = std::fopen(fpath.c_str(), "wb");
            if (!fo) throw std::runtime_error("cannot write scratch file " + fpath);
            for (int t : by_tid) {
                int64_t n = info[t].n_frags;
                std::string src = prefix(t) + ".frags";
                if (n) {
                    std::vector<FragRec> f = read_records<FragRec>(src, n);
                    for (auto &x : f) {
                        if (x.gap_off >= 0) x.gap_off += gap_base[t];
                        x.pad = ci[t];
                    }
                    if ((int64_t)std::fwrite(f.data(), sizeof(FragRec), f.size(), fo) != n)
                        throw std::runtime_error("write error on " + fpath);
                }
                std::remove(src.c_str());
            }
            if (std::fclose(fo) != 0) throw std::runtime_error("write error on " + fpath);
        }
        d.frags.open(fpath, n_tot);
        d.gaps.clear();
        d.gaps.reserve(g_tot);
        for (int t : tids) {
            std::vector<int32_t> g = read_records<int32_t>(prefix(t) + ".gaps", info[t].n_gaps);
            d.gaps.insert(d.gaps.end(), g.begin(), g.end());
            std::remove((prefix(t) + ".gaps").c_str());
        }

        auto to_global = [&](int t, int64_t local) -> int64_t {
            const ContigInfo &inf = info[t];
            const auto &ls = inf.lid_sorted;
            if (ls.empty()) return -1;
            int64_t pos = std::min<int64_t>(std::lower_bound(ls.begin(), ls.end(), local) - ls.begin(),
                                            (int64_t)ls.size() - 1);
            return ls[pos] == local ? base[t] + inf.lid_rank[pos] : -1;
        };

        // ---- inter-contig mates: groups of exactly two primary alignments with the same read name and barcode
        std::map<int, std::vector<WeirdRec>> adds_a, adds_b;
        int64_t n_inter = 0;
        for (int t : tids) n_inter += info[t].inter;
        if (n_inter) {
            std::vector<Mapped<InterRec>> maps(tids.size());
            std::vector<int64_t> offs{0};
            for (size_t c = 0; c < tids.size(); ++c) {
                maps[c].open(prefix(tids[c]) + ".inter", info[tids[c]].inter);
                offs.push_back(offs.back() + info[tids[c]].inter);
            }
            auto rec = [&](int64_t idx) -> const InterRec & {
                int64_t c = (int64_t)(std::upper_bound(offs.begin(), offs.end(), idx) - offs.begin()) - 1;
                return maps[c][idx - offs[c]];
            };
            std::vector<int64_t> o(n_inter);
            for (int64_t i = 0; i < n_inter; ++i) o[i] = i;
            {
                std::vector<uint64_t> qh(n_inter);
                for (int64_t i = 0; i < n_inter; ++i) qh[i] = rec(i).qhash;
                std::stable_sort(o.begin(), o.end(), [&](int64_t a, int64_t b) { return qh[a] < qh[b]; });
                std::vector<int64_t> two;   // positions in o of groups of exactly two
                int64_t i = 0;
                while (i < n_inter) {
                    int64_t j = i + 1;
                    while (j < n_inter && qh[o[j]] == qh[o[i]]) ++j;
                    if (j - i == 2) two.push_back(i);
                    i = j;
                }
                std::vector<std::pair<int64_t, int64_t>> pairs;
                pairs.reserve(two.size());
                for (int64_t p : two) pairs.emplace_back(o[p], o[p + 1]);
                std::vector<int64_t>().swap(o);
                std::vector<WeirdRec> ra, rb;
                for (const auto &pr : pairs) {
                    const InterRec &a = rec(pr.first), &b = rec(pr.second);
                    if (a.bcd != b.bcd) continue;
                    int wf = is_weird_pair(a, b, cut.inner_size_cutoff);
                    if (!wf) continue;
                    auto mk = [&](const InterRec &s) {
                        WeirdRec w;
                        std::memset(&w, 0, sizeof w);
                        w.frag_local = s.frag_local; w.qhash = s.qhash; w.tid = s.tid; w.start = s.start;
                        w.end = s.end; w.mapq = s.mapq; w.hp = s.hp; w.flag = s.flag; w.isize = s.isize;
                        w.mtid = s.mtid; w.mpos = s.mpos; w.wflag = wf;
                        return w;
                    };
                    adds_a[a.tid].push_back(mk(a));
                    adds_b[b.tid].push_back(mk(b));
                }
            }
            maps.clear();
            for (int t : tids)
                if (info[t].inter) std::remove((prefix(t) + ".inter").c_str());
        }

        // ---- discordant reads, one contig at a time: global fragment ids, class, sort by (fragment, start)
        std::string wpath = dir + "/weird.bin", cpath = dir + "/weird_class.bin";
        d.n_left_weird.assign(n_tot, 0);
        d.n_right_weird.assign(n_tot, 0);
        int64_t n_w = 0;
        FILE *wf_out = std::fopen(wpath.c_str(), "wb"), *cf_out = std::fopen(cpath.c_str(), "wb");
        if (!wf_out || !cf_out) throw std::runtime_error("cannot write scratch files in " + dir);
        Mapped<FragRec> &frags = d.frags;
        for (int t : tids) {
            std::string src = prefix(t) + ".weird";
            std::vector<WeirdRec> w = read_records<WeirdRec>(src, info[t].weird);
            std::remove(src.c_str());
            auto &aa = adds_a[t], &bb = adds_b[t];
            w.insert(w.end(), aa.begin(), aa.end());
            w.insert(w.end(), bb.begin(), bb.end());
            std::vector<WeirdRec>().swap(aa);
            std::vector<WeirdRec>().swap(bb);
            if (w.empty()) continue;
            std::vector<WeirdRec> kept;
            kept.reserve(w.size());
            for (auto &x : w) {
                int64_t gid = to_global(t, x.frag_local);
                if (gid < 0) continue;
                x.frag_local = gid;
                kept.push_back(x);
            }
            std::vector<WeirdRec>().swap(w);
            if (kept.empty()) continue;
            std::vector<int8_t> cls(kept.size());
            for (size_t i = 0; i < kept.size(); ++i) {
                const FragRec &fr = frags[kept[i].frag_local];
                cls[i] = ((int64_t)kept[i].start - fr.start < cut.inner_size_cutoff) ? 0
                         : (((int64_t)fr.end - kept[i].end < cut.inner_size_cutoff) ? 1 : 2);
            }
            std::vector<int64_t> o(kept.size());
            for (size_t i = 0; i < o.size(); ++i) o[i] = (int64_t)i;
            std::stable_sort(o.begin(), o.end(), [&](int64_t a, int64_t b) {
                if (kept[a].frag_local != kept[b].frag_local) return kept[a].frag_local < kept[b].frag_local;
                return kept[a].start < kept[b].start;
            });
            std::vector<WeirdRec> ws(kept.size());
            std::vector<int8_t> cs(kept.size());
            for (size_t i = 0; i < o.size(); ++i) {
                ws[i] = kept[o[i]];
                cs[i] = cls[o[i]];
                if (cs[i] == 0) d.n_left_weird[ws[i].frag_local]++;
                else if (cs[i] == 1) d.n_right_weird[ws[i].frag_local]++;
            }
            if (std::fwrite(ws.data(), sizeof(WeirdRec), ws.size(), wf_out) != ws.size() ||
                std::fwrite(cs.data(), 1, cs.size(), cf_out) != cs.size())
                throw std::runtime_error("write error in " + dir);
            n_w += (int64_t)ws.size();
        }
        if (std::fclose(wf_out) != 0 || std::fclose(cf_out) != 0) throw std::runtime_error("write error in " + dir);
        d.weird.open(wpath, n_w);
        d.weird_class.open(cpath, n_w);
        if (n_w && tids != by_tid) {   // contigs visited in contig order; global fragment ids follow tid order
            std::vector<int64_t> o(n_w);
            for (int64_t i = 0; i < n_w; ++i) o[i] = i;
            std::stable_sort(o.begin(), o.end(),
                             [&](int64_t a, int64_t b) { return d.weird[a].frag_local < d.weird[b].frag_local; });
            std::vector<WeirdRec> ws(n_w);
            std::vector<int8_t> cs(n_w);
            for (int64_t i = 0; i < n_w; ++i) { ws[i] = d.weird[o[i]]; cs[i] = d.weird_class[o[i]]; }
            d.weird.assign(std::move(ws));
            d.weird_class.assign(std::move(cs));
        }
        concat(&ContigInfo::weird_pairs, "weird_pairs", "weird_pairs.bin", d.weird_pairs);
        concat(&ContigInfo::split_ev, "split_ev", "split_ev.bin", d.split_ev);
        concat(&ContigInfo::clip_sites, "clip_sites", "clip_sites.bin", d.clip_sites);
        concat(&ContigInfo::mate_ev, "mate_ev", "mate_ev.bin", d.mate_ev);
        for (int t : tids) {
            ContigBins &b = d.bins[t];
            Mapped<int32_t> *dst[8] = {&b.depth_high, &b.depth_low, &b.hap, &b.twin_w1, &b.twin_w2, &b.twin_ov,
                                       &b.sig_clip, &b.sig_del};
            for (int k = 0; k < 8; ++k) dst[k]->open(prefix(t) + ".bin_" + BIN_FIELDS[k], info[t].n_bin[k]);
            info[t].lid_sorted.clear();
            info[t].lid_rank.clear();
        }
        for (int i = 0; i < ST_N; ++i) d.stats[i] = stats[i];
        d.odd_barcodes = odd;
        d.cutoffs = cut;
        d.scanned_tids = tids;
        d.peak_active_barcodes = peak_active;
        d.n_fragments_dropped = dropped;
        d.n_sa_cigar_reversed = sa_rev;
        d.n_clip_signals = n_clip;
        d.n_foldback_clips = n_fb;
        LOG_INFO("fragments: %lld kept (%lld dropped by read-count filter); weird read alignments: %lld; "
                 "deletion-type discordant pairs: %lld", (long long)n_tot, (long long)dropped, (long long)n_w,
                 (long long)d.weird_pairs.size());
    }
};

}  // namespace

void scan_genome(const Config &cfg, const Genome &genome, const Cutoffs &cut, const std::string &scratch, ScanData &out) {
    std::vector<int> tids = target_contigs(cfg, genome);
    int64_t total_mapped = 0;
    for (int t : tids) total_mapped += genome.mapped[t];
    // gap sampling rate so that ~gap_sample_max gaps are retained (all for small inputs)
    double rate = std::min(1.0, (double)cfg.gap_sample_max / (double)std::max<int64_t>(total_mapped, 1));
    uint64_t threshold = rate >= 1.0 ? UINT64_MAX : (uint64_t)(rate * 18446744073709551616.0);
    std::map<int, double> est;
    for (int t : tids) est[t] = scan_estimate_mb(genome.mapped[t]);
    double budget = cfg.memory_mb > 0 ? (double)(cfg.memory_mb - MAIN_RESERVE_MB) : std::numeric_limits<double>::infinity();
    budget = std::max(budget, 1.0);
    int workers = std::max<int>(1, std::min<int64_t>(cfg.n_thread, (int64_t)tids.size()));
    if (cfg.memory_mb > 0) {
        std::vector<double> big;
        for (auto &kv : est) big.push_back(kv.second);
        std::sort(big.begin(), big.end(), std::greater<double>());
        int fit = 0;
        double acc = 0;
        for (double e : big) {
            if (fit && acc + e > budget) break;
            acc += e;
            ++fit;
        }
        workers = std::max(1, std::min(workers, fit));
    }
    int pool = cfg.n_thread > 1 ? cfg.n_thread : 0;
    ScanParams params = scan_params(cfg);
    params.gap_cutoff = (int)cut.gap_distance_cutoff;
    params.inner_size_cutoff = (int)cut.inner_size_cutoff;
    params.gap_sample_threshold = threshold;
    params.decompress_threads = pool ? -1 : 0;
    std::vector<int> order = tids;   // largest contigs first
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return genome.mapped[a] > genome.mapped[b]; });
    Collector col(cfg, cut, tids, scratch);
    std::mutex m;
    std::condition_variable cv;
    double in_use = 0;
    std::vector<std::pair<std::string, double>> timings;
    int n_workers = std::max<int>(1, std::min<int64_t>(cfg.n_thread, (int64_t)order.size()));
    LOG_INFO("scanning %zu contig(s) with %d worker thread(s) (%d of the largest contigs fit the memory budget at "
             "once)%s%s", order.size(), n_workers, workers,
             pool ? fmt(" and a shared pool of %d decompression thread(s)", pool).c_str() : "",
             cfg.memory_mb > 0 ? fmt("; memory budget %ld MB", cfg.memory_mb).c_str() : "");
    if (pool) set_shared_decompress_pool(pool);
    try {
        parallel_tasks((int64_t)order.size(), n_workers, [&](int64_t i) {
            int t = order[i];
            double need = std::min(est[t], budget);   // a contig larger than the budget runs alone
            {
                std::unique_lock<std::mutex> lk(m);
                cv.wait(lk, [&] { return !(in_use > 0 && in_use + need > budget); });
                in_use += need;
            }
            try {
                double t0 = now_seconds();
                std::unique_ptr<ScanResult> r(new ScanResult());
                scan_contig(cfg.bam, t, genome.lengths[t], params, *r, col.prefix(t));
                col.add(t, *r);
                r.reset();
                std::lock_guard<std::mutex> lk(m);
                timings.emplace_back(genome.names[t], py_round_value(now_seconds() - t0, 2));
            } catch (...) {
                std::lock_guard<std::mutex> lk(m);
                in_use -= need;
                cv.notify_all();
                throw;
            }
            std::lock_guard<std::mutex> lk(m);
            in_use -= need;
            cv.notify_all();
        });
    } catch (...) {
        if (pool) set_shared_decompress_pool(0);
        throw;
    }
    if (pool) set_shared_decompress_pool(0);
    double t0 = now_seconds();
    col.finish(out);
    out.timings = timings;
    LOG_INFO("merged per-contig scan results in %.1f s", now_seconds() - t0);
}

int64_t effective_reads(const ScanData &d) {
    return d.stat("output") - d.stat("duplicate") - d.stat("secondary") - d.stat("supplementary");
}

void write_statistics(const std::string &path, const std::string &bam, const ScanData &d) {
    double tot = (double)std::max<int64_t>(d.stat("total"), 1), out = (double)std::max<int64_t>(d.stat("output"), 1);
    auto pc = [](int64_t x, double den) { return fmt("%.2f", x / den * 100); };
    auto S = [&](const char *k) { return std::to_string(d.stat(k)); };
    OutFile f(path);
    f.write("####statistics####\n\n");
    f.write("bam file =  " + bam + "\n");
    f.write("total read count =  " + S("total") + "\n");
    f.write("unmapped read count = " + S("unmapped") + " (" + pc(d.stat("unmapped"), tot) + "%)\n");
    f.write("supplementary alignments = " + S("supplementary") + " (" + pc(d.stat("supplementary"), tot) + "%)\n");
    f.write("secondary alignments = " + S("secondary") + " (" + pc(d.stat("secondary"), tot) + "%)\n");
    f.write("duplications = " + S("duplicate") + " (" + pc(d.stat("duplicate"), tot) + "%)\n\n");
    f.write("output alignment count = " + S("output") + "\n");
    f.write("reads with MapQ >=30 = " + S("mapq30") + " (" + pc(d.stat("mapq30"), out) + "%)\n");
    f.write("reads with MapQ in [20,30) =  " + S("mapq20") + " (" + pc(d.stat("mapq20"), out) + "%)\n");
    f.write("reads with MapQ in [10,20) =  " + S("mapq10") + " (" + pc(d.stat("mapq10"), out) + "%)\n");
    f.write("reads without barcode info =  " + S("no_bx") + " (" + pc(d.stat("no_bx"), out) + "%)\n");
    f.write("reads without phasing info =  " + S("no_hp") + " (" + pc(d.stat("no_hp"), out) + "%)\n");
    f.write("number of effective reads  =  " + std::to_string(effective_reads(d)) + "\n");
    f.close();
}

std::string decode_barcode(uint64_t key, const std::unordered_map<uint64_t, std::string> &odd) {
    if (key >> 63) {
        static const char B[4] = {'A', 'C', 'G', 'T'};
        uint64_t seq = key & 0xFFFFFFFFULL;
        int64_t suffix = (int64_t)((key >> 32) & 0x3FFFFFFFULL);
        std::string s(16, 'A');
        for (int i = 0; i < 16; ++i) s[i] = B[(seq >> (30 - 2 * i)) & 3];
        return s + "-" + std::to_string(suffix);
    }
    auto it = odd.find(key);
    if (it != odd.end()) return it->second;
    return fmt("BX%016llx", (unsigned long long)key);
}

}  // namespace lsv
