// One validation step for small deletions from all evidence sources (port of small_deletions.py).
#pragma once
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "haplotypes.h"
#include "svcall.h"

namespace lsv {

struct Candidate {
    std::string chrom;
    int64_t start, end;
    std::string source;          // asm, split, pc, rp
    SVCall call;
    std::vector<std::pair<std::string, int64_t>> ev;   // sp_reads, sp_barcodes, pc_barcodes, pc_clipped
};

struct ValidateSummary {
    int64_t candidates = 0, events = 0, called = 0, no_haplotype_loss = 0;
    std::vector<std::pair<std::string, int64_t>> by_source;   // first-seen order
};

std::vector<SVCall> validate(const std::vector<Candidate> &cands, HapDepth *hap_depth, ValidateSummary &summary,
                             int min_support = 3, int strong_reads = 5, int strong_read_barcodes = 4,
                             int strong_pair_barcodes = 5, double strong_ratio = 0.7, int loss_min_size = 80,
                             double loss_min_ratio = 0.8, double max_ratio = 0.7, double clear_gone = 0.15,
                             int clear_support = 2);

}  // namespace lsv
