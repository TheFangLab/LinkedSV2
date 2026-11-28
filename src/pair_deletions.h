// Mid-size deletions from discordant read pairs with clip-refined breakpoints (port of pair_deletions.py).
#pragma once
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "reference.h"

namespace lsv {

struct ClipProfile {
    std::vector<int32_t> cov, rclip, lclip, h1, h2;
    int64_t n_foldback = 0;
};
// per region [beg, end): coverage, right/left clip positions, HP1/HP2 coverage (the former _scan.clip_profiles)
std::vector<ClipProfile> clip_profiles(const std::string &bam, int tid, const std::vector<std::pair<int64_t, int64_t>> &regs,
                                       int min_mapq, int min_clip, bool drop_foldback, int fk, int fwin, int fsa,
                                       const std::string &ref, int frw);

struct PairClipSummary {
    int64_t clusters = 0, candidates = 0, no_clipped_breakpoints = 0, depth_rejected = 0, haplotype_rejected = 0,
            foldback_clips_ignored = 0, deletions = 0, few_barcodes_haplotype = 0;
};

std::string call_pair_clip_deletions(const std::string &bam, const Genome &genome, const std::string &clusters_text,
                                     int min_barcodes, double max_depth_ratio, const std::string &ref,
                                     bool drop_foldback, double hap_max_ratio, int n_threads, PairClipSummary &summary,
                                     int min_mapq = 20, int min_size = 50, double hap_min_flank = 3.0,
                                     int hap_min_barcodes = 0, double expected_depth = 0.0, double hap_gone = 0.15);

}  // namespace lsv
