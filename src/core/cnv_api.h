// In-memory ports of the original LinkedSV programs `cnv_detection` and
// `small_deletion_detection`.  The algorithms are unchanged; only I/O moved
// from text files (hap_depth.txt / bcd22 / weird read clusters) to arrays and
// strings passed from Python.  Results are returned as BEDPE text.
#ifndef LINKEDSV_CNV_API_H
#define LINKEDSV_CNV_API_H

#include <stdint.h>
#include <string>
#include <vector>

namespace lsv {

struct CnvInput {
    // per-bin haplotype depth, 8 floats per bin:
    // all_hi, all_tot, h1_hi, h1_tot, h2_hi, h2_tot, h0_hi, h0_tot
    std::vector<float> depth;
    std::vector<int64_t> offsets;      // n_chr + 1 bin offsets
    std::vector<std::string> names;    // contig names
    std::vector<int32_t> gaps;         // reference gaps: (tid, start, end) triples
    int bin_size = 100;
};

#pragma pack(push, 4)
struct CnvFrag {
    int32_t tid, start, end, hp0, hp1, hp2, n_reads, n_high;
};
#pragma pack(pop)
static_assert(sizeof(CnvFrag) == 32, "CnvFrag layout");

// n_threads: contigs segmented concurrently; max_bins: bins of the contigs in flight (<= 0: no limit; about
// 130 bytes each)
std::string cnv_detection_run(const CnvInput &in, double alpha, double min_lrr, int32_t min_size, int n_threads = 1,
                              int64_t max_bins = 0);
// clusters: content of the weird-read cluster file (14 tab-separated columns per line)
std::string small_deletion_run(const CnvInput &in, const std::vector<CnvFrag> &frags,
                               const std::string &clusters);

} // namespace lsv
#endif
