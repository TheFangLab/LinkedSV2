#include "split_reads.h"

#include <algorithm>
#include <map>
#include <numeric>
#include <unordered_set>

#include "assembly.h"
#include "util.h"

namespace lsv {

std::vector<SplitCluster> cluster_records(const Mapped<SplitEvRec> &ev, int tol) {
    std::vector<SplitCluster> out;
    int64_t n = ev.size();
    if (n == 0) return out;
    std::vector<int64_t> o(n);
    std::iota(o.begin(), o.end(), 0);
    auto ins = [&](int64_t i) { return ev[i].kind >= 2 ? 1 : 0; };
    std::stable_sort(o.begin(), o.end(), [&](int64_t a, int64_t b) {   // lexsort((size, pos, is_ins, tid))
        if (ev[a].tid != ev[b].tid) return ev[a].tid < ev[b].tid;
        if (ins(a) != ins(b)) return ins(a) < ins(b);
        if (ev[a].pos != ev[b].pos) return ev[a].pos < ev[b].pos;
        return ev[a].size < ev[b].size;
    });
    int64_t i = 0;
    while (i < n) {
        const SplitEvRec &a = ev[o[i]];
        int64_t j = i + 1;
        while (j < n) {
            const SplitEvRec &b = ev[o[j]];
            if (!(b.tid == a.tid && ins(o[j]) == ins(o[i]) && (int64_t)b.pos - a.pos <= tol &&
                  std::llabs((int64_t)b.size - a.size) <= tol))
                break;
            ++j;
        }
        std::map<std::pair<int64_t, int64_t>, int64_t> mode;
        std::unordered_set<uint64_t> bcds;
        std::array<int64_t, 3> hc{0, 0, 0};
        for (int64_t k = i; k < j; ++k) {
            const SplitEvRec &r = ev[o[k]];
            mode[{r.pos, r.size}]++;
            bcds.insert(r.bcd);
            hc[std::min(std::max<int>(r.hp, 0), 2)]++;
        }
        int64_t best = 0;
        for (const auto &kv : mode) best = std::max(best, kv.second);
        std::pair<int64_t, int64_t> ps{0, 0};
        for (const auto &kv : mode)
            if (kv.second == best) { ps = kv.first; break; }   // smallest (pos, size) among the most common
        out.push_back(SplitCluster{a.tid, ins(o[i]) ? "INS" : "DEL", ps.first, ps.second, j - i, (int64_t)bcds.size(), hc});
        i = j;
    }
    return out;
}

namespace {
bool tandem_too_long(const Reference &ref, const std::string &chrom, int64_t pos, int64_t size, int max_shift) {
    int64_t fs = std::max<int64_t>(0, pos - 2000);
    std::string seq = ref.fetch(chrom, fs, pos + size + 2000);
    return tandem_shift(seq, pos - fs, pos - fs + size) > max_shift;
}
}  // namespace

std::string call_split_read_indels(const Genome &genome, const Reference &ref, const Mapped<SplitEvRec> &ev,
                                   int min_reads, int min_barcodes, int max_tandem_shift, bool insertions,
                                   bool use_haplotypes, int hap_min_reads, int hap_min_barcodes,
                                   int hap_mixed_min_reads, HapDepth *hap_depth, SplitSummary &summary, int min_size,
                                   int depth_min_reads, int depth_min_barcodes) {
    summary = SplitSummary();
    summary.records = ev.size();
    std::vector<SplitCluster> clusters = cluster_records(ev);
    summary.clusters = (int64_t)clusters.size();
    struct Acc { SplitCluster c; std::string extra; };
    std::vector<Acc> accepted;
    std::vector<SplitCluster> pending;
    for (const auto &c : clusters) {
        if (c.size < min_size) continue;
        if (c.svtype == "INS" && !insertions) continue;
        int64_t phased = c.hc[1] + c.hc[2];
        bool mixed = std::min(c.hc[1], c.hc[2]) > 0, one_hap = phased > 0 && !mixed, ok = true;
        if (c.n_reads < min_reads || c.n_barcodes < min_barcodes) {
            if (use_haplotypes && one_hap && c.n_reads >= hap_min_reads && c.n_barcodes >= hap_min_barcodes)
                summary.haplotype_rescued++;
            else
                ok = false;
        }
        if (ok && use_haplotypes && mixed && c.n_reads < hap_mixed_min_reads) {
            if (c.svtype == "INS" && std::min(c.hc[1], c.hc[2]) >= 2) summary.hom_insertions_rescued++;
            else { summary.haplotype_rejected++; ok = false; }
        }
        if (ok) accepted.push_back({c, ""});
        else if (use_haplotypes && hap_depth && c.svtype == "DEL" && c.n_reads >= depth_min_reads &&
                 c.n_barcodes >= depth_min_barcodes)
            pending.push_back(c);
    }
    if (!pending.empty()) {
        std::vector<int> order;
        std::map<int, std::vector<SplitCluster>> by_tid;
        for (const auto &c : pending) {
            if (!by_tid.count(c.tid)) order.push_back(c.tid);
            by_tid[c.tid].push_back(c);
        }
        for (int tid : order) {
            const auto &cs = by_tid[tid];
            std::vector<std::pair<int64_t, int64_t>> iv;
            for (const auto &c : cs) iv.emplace_back(c.pos, c.pos + c.size);
            auto states = hap_depth->deletion_states(genome.names[tid], iv);
            summary.depth_checked += (int64_t)cs.size();
            for (size_t k = 0; k < cs.size(); ++k) {
                const HapState &st = states[k];
                const auto &hc = cs[k].hc;
                if (st.genotype == "1/1") summary.depth_rescued_hom++;
                else if (st.genotype == "0/1" && (st.hap() == 1 || st.hap() == 2) && hc[st.hap()] > 0 &&
                         hc[3 - st.hap()] == 0)
                    summary.depth_rescued_het++;
                else continue;
                accepted.push_back({cs[k], fmt(";HP_DEPTH_RATIO=%.2f,%.2f;DEPTH_RATIO=%.2f;GT=", st.r1, st.r2, st.ratio) +
                                               st.genotype});
            }
        }
        std::stable_sort(accepted.begin(), accepted.end(), [](const Acc &a, const Acc &b) {
            if (a.c.tid != b.c.tid) return a.c.tid < b.c.tid;
            if (a.c.pos != b.c.pos) return a.c.pos < b.c.pos;
            if (a.c.svtype != b.c.svtype) return a.c.svtype < b.c.svtype;
            return a.c.size < b.c.size;
        });
    }
    std::string lines;
    for (const auto &a : accepted) {
        const SplitCluster &c = a.c;
        const std::string &chrom = genome.names[c.tid];
        int64_t end;
        if (c.svtype == "DEL") {
            if (max_tandem_shift > 0 && tandem_too_long(ref, chrom, c.pos, c.size, max_tandem_shift)) {
                summary.removed_tandem++;
                continue;
            }
            end = c.pos + c.size;
        } else {
            end = c.pos;
        }
        lines += fmt("%s\t%lld\t%lld\t%s\t%lld\t%lld\t%s\t.\t%lld\t%lld\tPASS\tSVMETHOD=split_reads;READS=%lld;"
                     "BARCODES=%lld;HP_READS=%lld,%lld,%lld", chrom.c_str(), (long long)c.pos, (long long)(c.pos + 1),
                     chrom.c_str(), (long long)end, (long long)(end + 1), c.svtype.c_str(), (long long)c.size,
                     (long long)c.n_reads, (long long)c.n_reads, (long long)c.n_barcodes, (long long)c.hc[1],
                     (long long)c.hc[2], (long long)c.hc[0]) + a.extra + "\n";
        if (c.svtype == "INS") summary.insertions++; else summary.deletions++;
    }
    return lines;
}

std::string split_deletion_candidates(const Genome &genome, const Reference &ref, const Mapped<SplitEvRec> &ev,
                                      int min_reads, int min_size, int max_tandem_shift) {
    std::string lines;
    for (const auto &c : cluster_records(ev)) {
        if (c.svtype != "DEL" || c.size < min_size || c.n_reads < min_reads) continue;
        const std::string &chrom = genome.names[c.tid];
        if (max_tandem_shift > 0 && tandem_too_long(ref, chrom, c.pos, c.size, max_tandem_shift)) continue;
        int64_t end = c.pos + c.size;
        lines += fmt("%s\t%lld\t%lld\t%s\t%lld\t%lld\tDEL\t.\t%lld\t%lld\tPASS\tSVMETHOD=split_reads;READS=%lld;"
                     "BARCODES=%lld;HP_READS=%lld,%lld,%lld\n", chrom.c_str(), (long long)c.pos, (long long)(c.pos + 1),
                     chrom.c_str(), (long long)end, (long long)(end + 1), (long long)c.size, (long long)c.n_reads,
                     (long long)c.n_reads, (long long)c.n_barcodes, (long long)c.hc[1], (long long)c.hc[2],
                     (long long)c.hc[0]);
    }
    return lines;
}

}  // namespace lsv
