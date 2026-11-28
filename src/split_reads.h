// Small deletions and insertions from split reads and long CIGAR indels (port of split_reads.py).
#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "bamscan.h"
#include "haplotypes.h"
#include "reference.h"

namespace lsv {

struct SplitCluster {
    int tid;
    std::string svtype;
    int64_t pos, size, n_reads, n_barcodes;
    std::array<int64_t, 3> hc;   // reads unphased, HP1, HP2
};
std::vector<SplitCluster> cluster_records(const Mapped<SplitEvRec> &ev, int tol = 2);

struct SplitSummary {
    int64_t records = 0, clusters = 0, deletions = 0, insertions = 0, removed_tandem = 0, haplotype_rescued = 0,
            haplotype_rejected = 0, depth_rescued_hom = 0, depth_rescued_het = 0, depth_checked = 0,
            hom_insertions_rescued = 0;
};

std::string call_split_read_indels(const Genome &genome, const Reference &ref, const Mapped<SplitEvRec> &ev,
                                   int min_reads, int min_barcodes, int max_tandem_shift, bool insertions,
                                   bool use_haplotypes, int hap_min_reads, int hap_min_barcodes,
                                   int hap_mixed_min_reads, HapDepth *hap_depth, SplitSummary &summary,
                                   int min_size = 50, int depth_min_reads = 2, int depth_min_barcodes = 2);
std::string split_deletion_candidates(const Genome &genome, const Reference &ref, const Mapped<SplitEvRec> &ev,
                                      int min_reads = 2, int min_size = 50, int max_tandem_shift = 111);

}  // namespace lsv
