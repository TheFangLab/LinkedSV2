#include "pair_deletions.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>

#include "haplotypes.h"
#include "htslib/faidx.h"
#include "htslib/sam.h"
#include "scan_core.h"
#include "util.h"

namespace lsv {

std::vector<ClipProfile> clip_profiles(const std::string &bam, int tid, const std::vector<std::pair<int64_t, int64_t>> &regs,
                                       int min_mapq, int min_clip, bool drop_fb, int fk, int fwin, int fsa,
                                       const std::string &sref, int frw) {
    std::vector<ClipProfile> out(regs.size());
    samFile *fp = sam_open(bam.c_str(), "r");
    if (!fp) throw std::runtime_error("cannot open " + bam);
    sam_hdr_t *h = sam_hdr_read(fp);
    hts_idx_t *idx = h ? sam_index_load(fp, bam.c_str()) : nullptr;
    if (!h || !idx) {
        if (h) sam_hdr_destroy(h);
        sam_close(fp);
        throw std::runtime_error("cannot read header/index of " + bam);
    }
    bam1_t *b = bam_init1();
    int r = 0;
    const uint16_t excl = BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL;
    const char *contig = (tid >= 0 && tid < sam_hdr_nref(h)) ? sam_hdr_tid2name(h, tid) : nullptr;
    faidx_t *fai = nullptr;
    if (drop_fb && !sref.empty() && contig) {
        fai = fai_load(sref.c_str());
        if (!fai) {
            bam_destroy1(b); hts_idx_destroy(idx); sam_hdr_destroy(h); sam_close(fp);
            throw std::runtime_error("cannot load the FASTA index of " + sref);
        }
    }
    for (size_t k = 0; k < regs.size() && r >= -1; ++k) {
        int64_t beg = regs[k].first, end = regs[k].second;
        int64_t rbeg = beg - 1000 < 0 ? 0 : beg - 1000;
        std::string refseq = fai ? fetch_reference(fai, contig, beg - 1000, end + 1000, &rbeg) : std::string();
        ClipProfile &P = out[k];
        P.cov.assign((size_t)(end - beg), 0);
        P.h1.assign((size_t)(end - beg), 0);
        P.h2.assign((size_t)(end - beg), 0);
        hts_itr_t *itr = sam_itr_queryi(idx, tid, beg, end);
        if (!itr) continue;
        while ((r = sam_itr_next(fp, itr, b)) >= 0) {
            if (b->core.flag & excl) continue;
            if ((int)b->core.qual < min_mapq) continue;
            const uint32_t *cig = bam_get_cigar(b);
            int n = b->core.n_cigar;
            if (n == 0) continue;
            int64_t pos = b->core.pos;
            uint8_t *hpt = bam_aux_get(b, "HP");
            int hp = hpt ? (int)bam_aux2i(hpt) : 0;
            std::vector<int32_t> *hv = hp == 1 ? &P.h1 : (hp == 2 ? &P.h2 : nullptr);
            for (int i = 0; i < n; ++i) {
                int op = bam_cigar_op(cig[i]), len = bam_cigar_oplen(cig[i]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    int64_t lo = std::max(pos, beg), hi = std::min(pos + len, end);
                    for (int64_t x = lo; x < hi; ++x) P.cov[(size_t)(x - beg)]++;
                    if (hv)
                        for (int64_t x = lo; x < hi; ++x) (*hv)[(size_t)(x - beg)]++;
                }
                if (bam_cigar_type(op) & 2) pos += len;
            }
            int64_t rend = pos;
            if (bam_cigar_op(cig[n - 1]) == BAM_CSOFT_CLIP && (int)bam_cigar_oplen(cig[n - 1]) >= min_clip &&
                rend >= beg && rend <= end) {
                if (drop_fb && (is_foldback_clip(b, false, contig, fk, fwin, fsa) ||
                                is_foldback_clip_ref(b, false, refseq.data(), rbeg, (int64_t)refseq.size(), fk, frw)))
                    P.n_foldback++;
                else
                    P.rclip.push_back((int32_t)rend);
            }
            if (bam_cigar_op(cig[0]) == BAM_CSOFT_CLIP && (int)bam_cigar_oplen(cig[0]) >= min_clip &&
                b->core.pos >= beg && b->core.pos <= end) {
                if (drop_fb && (is_foldback_clip(b, true, contig, fk, fwin, fsa) ||
                                is_foldback_clip_ref(b, true, refseq.data(), rbeg, (int64_t)refseq.size(), fk, frw)))
                    P.n_foldback++;
                else
                    P.lclip.push_back((int32_t)b->core.pos);
            }
        }
        hts_itr_destroy(itr);
    }
    if (fai) fai_destroy(fai);
    bam_destroy1(b);
    hts_idx_destroy(idx);
    sam_hdr_destroy(h);
    sam_close(fp);
    if (r < -1) throw std::runtime_error("error while reading " + bam);
    return out;
}

namespace {

const int MAX_INNER = 2500, PC_FLANK_NEAR = 100, PC_FLANK_FAR = 600, MIN_CLIP = 10, MIN_GAP = 40;

struct Cluster {
    std::string chrom;
    std::vector<int64_t> end1, start2, inner;
    int64_t barcodes;
    bool low = false;
};

double median_i(std::vector<int64_t> v) {
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return n % 2 ? (double)v[n / 2] : ((double)v[n / 2 - 1] + (double)v[n / 2]) / 2.0;
}

std::vector<Cluster> parse_clusters(const std::string &text) {
    std::vector<Cluster> out;
    for (const auto &line : split(text, '\n')) {
        if (line.empty() || line[0] == '#') continue;
        auto c = split(line, '\t');
        auto parts = split(c[13], ';');
        if (parts.size() <= 1) continue;
        Cluster cl;
        cl.chrom = c[0];
        std::set<std::string> bc;
        for (size_t i = 1; i < parts.size(); ++i) {
            auto r = split(parts[i], '|');
            cl.end1.push_back(std::stoll(r[1]));
            cl.start2.push_back(std::stoll(r[2]));
            cl.inner.push_back(std::stoll(r[3]));
            bc.insert(r[4]);
        }
        cl.barcodes = (int64_t)bc.size();
        out.push_back(std::move(cl));
    }
    return out;
}

// (left, right, n_clipped_reads) from clip positions; false if none
bool refine_breakpoints(const std::vector<int32_t> &rclip, const std::vector<int32_t> &lclip, int64_t &L, int64_t &R,
                        int64_t &nclip) {
    std::map<int64_t, int64_t> rc, lc;
    for (auto p : rclip) rc[p]++;
    for (auto p : lclip) lc[p]++;
    std::vector<std::pair<int64_t, int64_t>> left;   // (count, pos)
    for (const auto &kv : rc) left.emplace_back(kv.second, kv.first);
    std::sort(left.begin(), left.end(), [](const std::pair<int64_t, int64_t> &a, const std::pair<int64_t, int64_t> &b) {
        return a.first != b.first ? a.first > b.first : a.second < b.second;
    });
    if (left.size() > 3) left.resize(3);
    bool found = false;
    for (const auto &l : left) {
        int64_t nl = l.first, Lp = l.second;
        bool any = false;
        int64_t nr = 0, Rp = 0;
        for (const auto &kv : lc) {
            if (kv.first < Lp + MIN_GAP) continue;
            if (!any || kv.second > nr || (kv.second == nr && kv.first < Rp)) { nr = kv.second; Rp = kv.first; any = true; }
        }
        if (!any) continue;
        if (!found || nl + nr > nclip) { L = Lp; R = Rp; nclip = nl + nr; found = true; }
    }
    return found;
}

double mean_i(const std::vector<int32_t> &v, size_t a, size_t b) {
    double s = 0;
    for (size_t i = a; i < b; ++i) s += v[i];
    return s / (double)(b - a);
}

// (inside mean / flank mean, flank mean) of a coverage array starting at reference position rb
std::pair<double, double> cov_ratio(const std::vector<int32_t> &cov, int64_t L, int64_t R, int64_t rb) {
    int64_t n = (int64_t)cov.size();
    auto clampi = [&](int64_t x) { return std::min(std::max<int64_t>(x, 0), n); };
    int64_t ia = clampi(L - rb), ib = clampi(R - rb);
    int64_t fa1 = clampi(std::max<int64_t>(0, L - rb - PC_FLANK_FAR)), fb1 = clampi(std::max<int64_t>(0, L - rb - PC_FLANK_NEAR));
    int64_t fa2 = clampi(R - rb + PC_FLANK_NEAR), fb2 = clampi(R - rb + PC_FLANK_FAR);
    if (fb1 < fa1) fb1 = fa1;
    if (fb2 < fa2) fb2 = fa2;
    int64_t nin = std::max<int64_t>(0, ib - ia), nfl = (fb1 - fa1) + (fb2 - fa2);
    double fs = 0;
    for (int64_t i = fa1; i < fb1; ++i) fs += cov[i];
    for (int64_t i = fa2; i < fb2; ++i) fs += cov[i];
    double fmean = nfl ? fs / (double)nfl : 0.0;
    if (nin == 0 || nfl == 0 || fmean <= 0) return {NAN, nfl ? fmean : 0.0};
    return {mean_i(cov, ia, ib) / fmean, fmean};
}

// HapState(...) genotype of LinkedSV 1.4's Python constructor
std::string py_hap_genotype(double ratio, double r1, double r2, double f1, double f2, double flank, double expected) {
    bool bad = expected > 0 && !(0.5 * expected <= flank && flank <= 2.0 * expected);
    if (bad) return "./.";
    if (ratio != ratio) return "./.";
    bool phased = f1 >= HAP_MIN_FLANK && f2 >= HAP_MIN_FLANK && r1 == r1 && r2 == r2;
    if (phased) {
        bool g1 = r1 <= HAP_GONE, g2 = r2 <= HAP_GONE;
        if (g1 && g2) return "1/1";
        if ((g1 && r2 >= HAP_KEPT) || (g2 && r1 >= HAP_KEPT)) return "0/1";
        if (r1 >= HAP_KEPT && r2 >= HAP_KEPT) return "0/0";
        return "./.";
    }
    if (ratio <= 0.2) return "1/1";
    if (0.3 <= ratio && ratio <= 0.7) return "0/1";
    if (ratio >= 0.85) return "0/0";
    return "./.";
}

}  // namespace

std::string call_pair_clip_deletions(const std::string &bam, const Genome &genome, const std::string &clusters_text,
                                     int min_barcodes, double max_depth_ratio, const std::string &ref,
                                     bool drop_foldback, double hap_max_ratio, int n_threads, PairClipSummary &summary,
                                     int min_mapq, int min_size, double hap_min_flank, int hap_min_barcodes,
                                     double expected_depth, double hap_gone) {
    summary = PairClipSummary();
    struct Item { Cluster cl; int64_t lo, hi; };
    std::map<std::string, std::vector<Item>> by_chrom;
    for (auto &cl : parse_clusters(clusters_text)) {
        summary.clusters++;
        bool low = cl.barcodes < min_barcodes;
        if ((low && !(hap_min_barcodes > 0 && cl.barcodes >= hap_min_barcodes)) || median_i(cl.inner) >= MAX_INNER) continue;
        cl.low = low;
        int64_t lo = (int64_t)median_i(cl.end1) - 50, hi = (int64_t)median_i(cl.start2) + 50;
        if (hi - lo < min_size) continue;
        by_chrom[cl.chrom].push_back({cl, lo, hi});
    }
    struct Chunk { std::string chrom; std::vector<const Item *> items; std::vector<std::pair<int64_t, int64_t>> regions; };
    std::vector<Chunk> chunks;
    int64_t n_all = 0;
    for (auto &kv : by_chrom) n_all += (int64_t)kv.second.size();
    int64_t denom = std::max<int64_t>(1, 4 * (int64_t)n_threads);
    int64_t size = std::max<int64_t>(8, std::min<int64_t>(64, (n_all + denom - 1) / denom));
    std::vector<std::string> chroms;
    for (auto &kv : by_chrom) chroms.push_back(kv.first);
    std::stable_sort(chroms.begin(), chroms.end(),
                     [&](const std::string &a, const std::string &b) { return genome.name2tid.at(a) < genome.name2tid.at(b); });
    for (const auto &chrom : chroms) {
        const auto &items = by_chrom[chrom];
        for (size_t i = 0; i < items.size(); i += size) {
            Chunk ch;
            ch.chrom = chrom;
            for (size_t j = i; j < std::min(items.size(), i + (size_t)size); ++j) {
                ch.items.push_back(&items[j]);
                ch.regions.emplace_back(std::max<int64_t>(0, items[j].lo - PC_FLANK_FAR), items[j].hi + PC_FLANK_FAR);
            }
            chunks.push_back(std::move(ch));
        }
    }
    std::vector<std::vector<ClipProfile>> profiles(chunks.size());
    std::atomic<size_t> next(0);
    std::exception_ptr err;
    std::mutex m;
    auto body = [&] {
        for (;;) {
            size_t i = next.fetch_add(1);
            if (i >= chunks.size()) return;
            try {
                profiles[i] = clip_profiles(bam, genome.name2tid.at(chunks[i].chrom), chunks[i].regions, min_mapq, MIN_CLIP,
                                            drop_foldback, 12, 100, 2000, ref, 50);
            } catch (...) {
                std::lock_guard<std::mutex> lk(m);
                if (!err) err = std::current_exception();
                next.store(chunks.size());
                return;
            }
        }
    };
    int nt = (n_threads > 1 && chunks.size() > 1) ? n_threads : 1;
    std::vector<std::thread> th;
    for (int w = 1; w < nt; ++w) th.emplace_back(body);
    body();
    for (auto &t : th) t.join();
    if (err) std::rethrow_exception(err);
    std::string lines;
    for (size_t c = 0; c < chunks.size(); ++c) {
        for (size_t k = 0; k < chunks[c].items.size(); ++k) {
            const Item &it = *chunks[c].items[k];
            const ClipProfile &P = profiles[c][k];
            int64_t rb = chunks[c].regions[k].first;
            summary.candidates++;
            summary.foldback_clips_ignored += P.n_foldback;
            std::vector<int32_t> rcs, lcs;
            for (auto p : P.rclip)
                if (p >= it.lo && p <= it.hi) rcs.push_back(p);
            for (auto p : P.lclip)
                if (p >= it.lo && p <= it.hi) lcs.push_back(p);
            int64_t L = 0, R = 0, nclip = 0;
            if (!refine_breakpoints(rcs, lcs, L, R, nclip)) { summary.no_clipped_breakpoints++; continue; }
            if (R - L < min_size) continue;
            auto rf = cov_ratio(P.cov, L, R, rb);
            double ratio = rf.first;
            if (ratio != ratio) continue;
            auto h1 = cov_ratio(P.h1, L, R, rb), h2 = cov_ratio(P.h2, L, R, rb);
            double r1 = h1.first, f1 = h1.second, r2 = h2.first, f2 = h2.second;
            bool phased = f1 >= hap_min_flank && f2 >= hap_min_flank && r1 == r1 && r2 == r2;
            double hap_min = phased ? std::min(r1, r2) : NAN;
            if (ratio > max_depth_ratio) { summary.depth_rejected++; continue; }
            if (hap_max_ratio > 0 && phased && hap_min > hap_max_ratio) { summary.haplotype_rejected++; continue; }
            if (it.cl.low) {
                std::string gt = py_hap_genotype(ratio, r1, r2, f1, f2, rf.second, expected_depth);
                bool ph = f1 >= HAP_MIN_FLANK && f2 >= HAP_MIN_FLANK && r1 == r1 && r2 == r2;
                int hap = gt == "1/1" ? 3 : (gt == "0/1" && ph ? (r1 <= HAP_GONE ? 1 : 2) : 0);
                bool ok = gt == "1/1" || (gt == "0/1" && (hap == 1 || hap == 2) && std::min(r1, r2) <= hap_gone);
                if (!ok) continue;
                summary.few_barcodes_haplotype++;
            }
            int64_t n = (int64_t)it.cl.inner.size();
            std::string hp_info = phased ? fmt(";HP_DEPTH_RATIO=%.2f,%.2f", r1, r2) : "";
            lines += fmt("%s\t%lld\t%lld\t%s\t%lld\t%lld\tDEL\t.\t%lld\t%lld\tPASS\tSVMETHOD=pair_clip;PAIRS=%lld;"
                         "BARCODES=%lld;CLIPPED=%lld;DEPTH_RATIO=%.2f", it.cl.chrom.c_str(), (long long)L,
                         (long long)(L + 1), it.cl.chrom.c_str(), (long long)R, (long long)(R + 1), (long long)(R - L),
                         (long long)n, (long long)n, (long long)it.cl.barcodes, (long long)nclip, ratio) + hp_info + "\n";
            summary.deletions++;
        }
    }
    return lines;
}

}  // namespace lsv
