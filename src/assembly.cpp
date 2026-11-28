#include "assembly.h"

#include <algorithm>
#include <atomic>
#include <mutex>
#include <thread>

#include "asm_window.h"
#include "util.h"

namespace lsv {

namespace {
const int THIN_BUCKET = 100;           // bp; start-position bucket for the local depth cap
const int EXCLUDE_FLAGS = 0x900 | 0x400;
}  // namespace

std::vector<std::tuple<int, int64_t, int64_t>> assembly_windows(const Genome &genome, const std::vector<int> &tids,
                                                                int64_t size, int64_t overlap) {
    int64_t step = size - overlap;
    std::vector<std::tuple<int, int64_t, int64_t>> out;
    for (int t : tids) {
        int64_t L = genome.lengths[t], s = 0;
        while (s < L) {
            int64_t e = std::min(s + size, L);
            out.emplace_back(t, s, e);
            if (e == L) break;
            s += step;
        }
    }
    return out;
}

std::pair<int64_t, int64_t> left_normalize(const std::string &ref, int64_t s, int64_t e) {
    while (s > 0 && e - 1 < (int64_t)ref.size() && ref[s - 1] == ref[e - 1]) { --s; --e; }
    return {s, e};
}

int64_t tandem_shift(const std::string &ref, int64_t s, int64_t e) {
    int64_t ls = left_normalize(ref, s, e).first;
    int64_t rs = s, re = e;
    while (re < (int64_t)ref.size() && ref[rs] == ref[re]) { ++rs; ++re; }
    return rs - ls;
}

std::string run_local_assembly(const Config &cfg, const Genome &genome, const Reference &ref,
                               const std::vector<int> &tids, AssemblySummary &summary) {
    if (cfg.assembly_mode != "full") throw InputError("only full assembly mode is supported by LinkedSV 2.0");
    AsmParams P;
    P.bam = cfg.bam;
    P.fasta = ref.fasta;
    P.exclude_flags = EXCLUDE_FLAGS;
    P.thin_bucket = THIN_BUCKET;
    P.per_bucket = cfg.assembly_max_local_depth > 0
                       ? std::max(1, (int)(cfg.assembly_max_local_depth * THIN_BUCKET / (double)ASSEMBLY_READ_LENGTH + 0.5))
                       : 0;
    P.max_depth = cfg.assembly_max_depth;
    if (cfg.assembly_haplotypes == "split") P.groups = {{3, 1}, {5, 2}};
    else if (cfg.assembly_haplotypes == "both") P.groups = {{7, 0}, {3, 1}, {5, 2}};
    else P.groups = {{7, 0}};
    // fermi-lite options of Fermikit's 'fermi2.pl unitig -l 151' (assembly.fermikit_options)
    fml_opt_init(&P.fml);
    P.fml.n_threads = 1;
    int k_unitig = 51 + (int)((ASSEMBLY_READ_LENGTH - 101) * 0.4 + 0.499);
    int k_merge = (int)(ASSEMBLY_READ_LENGTH * 0.75) + 1;
    P.fml.min_asm_ovlp = k_unitig;
    P.fml.min_merge_len = k_merge;
    P.fml.mag_opt.min_ovlp = k_unitig + 5;
    if (cfg.assembly_graph == "fermikit") {
        P.fml.mag_opt.flag = MAG_F_NO_SIMPL;
        P.fml.mag_opt.max_bdiff = 1 << 30;
        P.fml.mag_opt.trim_len = k_unitig;
        P.fml.mag_opt.trim_depth = 6;
    }
    P.extend_unitigs = cfg.assembly_extend_unitigs;
    P.call_insertions = cfg.call_insertions;
    P.max_tandem_shift = cfg.max_tandem_shift;
    P.min_del = MIN_DEL;

    auto wins = assembly_windows(genome, tids, cfg.assembly_window, cfg.assembly_window_overlap);
    LOG_INFO("local assembly (%s, %s graph cleaning) of %zu region(s) with %d thread(s) (fermi-lite %s, minimap2 %s)",
             cfg.assembly_mode.c_str(), cfg.assembly_graph.c_str(), wins.size(), cfg.n_thread, asm_fml_version(),
             asm_mm2_version());
    std::vector<AsmWindowResult> results(wins.size());
    std::vector<double> seconds(wins.size(), 0.0);
    std::atomic<size_t> next(0), done(0);
    std::mutex m;
    double t_last = now_seconds();
    std::exception_ptr err;
    auto body = [&] {
        for (;;) {
            size_t i = next.fetch_add(1);
            if (i >= wins.size()) return;
            try {
                double t0 = now_seconds();
                int tid = std::get<0>(wins[i]);
                assemble_window(P, tid, std::get<1>(wins[i]), std::get<2>(wins[i]), genome.lengths[tid],
                                genome.names[tid], 0, results[i]);
                seconds[i] = now_seconds() - t0;
            } catch (...) {
                std::lock_guard<std::mutex> lk(m);
                if (!err) err = std::current_exception();
                next.store(wins.size());
                return;
            }
            size_t d = ++done;
            std::lock_guard<std::mutex> lk(m);
            if (now_seconds() - t_last > 60) {
                LOG_INFO("assembled %zu/%zu windows", d, wins.size());
                t_last = now_seconds();
            }
        }
    };
    std::vector<std::thread> th;
    for (int w = 1; w < std::max(1, cfg.n_thread); ++w) th.emplace_back(body);
    body();
    for (auto &t : th) t.join();
    if (err) std::rethrow_exception(err);

    int64_t window_bp = 0, assembled = 0, skipped_depth = 0, skipped_few = 0, contigs = 0, dels = 0, ins = 0,
            thinned = 0, removed = 0;
    double sec_total = 0, sec_max = 0;
    for (const auto &w : wins) window_bp += std::get<2>(w) - std::get<1>(w);
    std::string lines;
    for (size_t i = 0; i < wins.size(); ++i) {   // window order: output independent of thread timing
        const AsmWindowResult &r = results[i];
        sec_total += seconds[i];
        sec_max = std::max(sec_max, seconds[i]);
        if (!r.skipped.empty()) {
            if (r.skipped == "depth") ++skipped_depth;
            else ++skipped_few;
            continue;
        }
        ++assembled;
        if (r.n_assembled_reads < r.n_reads) { ++thinned; removed += r.n_reads - r.n_assembled_reads; }
        contigs += r.n_contigs;
        int tid = std::get<0>(wins[i]);
        int64_t ws = std::get<1>(wins[i]);
        const std::string &chrom = genome.names[tid];
        for (const AsmCall &d : r.calls) {
            int64_t p1 = ws + d.start, p2 = ws + d.end;
            int64_t size = d.svtype == "INS" ? d.ins_len : d.end - d.start;
            std::string hap_info = d.hap ? ";ASM_HAP=" + (d.hap == 3 ? std::string("both") : std::to_string(d.hap)) : "";
            lines += fmt("%s\t%lld\t%lld\t%s\t%lld\t%lld\t%s\t.\t%lld\t30\tPASS\tSVMETHOD=local_assembly;DEPTH=%d",
                         chrom.c_str(), (long long)p1, (long long)(p1 + 1), chrom.c_str(), (long long)p2,
                         (long long)(p2 + 1), d.svtype.c_str(), (long long)size, d.depth) + hap_info + "\n";
            if (d.svtype == "INS") ++ins; else ++dels;
        }
    }
    auto I = [](int64_t x) { return std::to_string(x); };
    summary.items = {{"mode", "\"" + cfg.assembly_mode + "\""}, {"graph", "\"" + cfg.assembly_graph + "\""},
                     {"window", I(cfg.assembly_window)}, {"overlap", I(cfg.assembly_window_overlap)},
                     {"windows", I((int64_t)wins.size())}, {"window_bp", I(window_bp)}, {"assembled", I(assembled)},
                     {"skipped_depth", I(skipped_depth)}, {"skipped_few_reads", I(skipped_few)},
                     {"contigs", I(contigs)}, {"deletions", I(dels)}, {"insertions", I(ins)},
                     {"thinned_windows", I(thinned)}, {"reads_removed_by_thinning", I(removed)},
                     {"window_seconds_total", py_round(sec_total, 1)}, {"window_seconds_max", py_round(sec_max, 2)}};
    LOG_INFO("local assembly: %lld windows assembled, %lld skipped (depth) / %lld (few reads), %lld deletion and %lld "
             "insertion calls", (long long)assembled, (long long)skipped_depth, (long long)skipped_few, (long long)dels,
             (long long)ins);
    return lines;
}

}  // namespace lsv
