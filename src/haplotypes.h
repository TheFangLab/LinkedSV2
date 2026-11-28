// Haplotype-resolved read depth of deletion intervals (port of haplotypes.py; the pile-up is native,
// core/hap_depth.cpp).
#pragma once
#include <cmath>
#include <map>
#include <mutex>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "bamscan.h"
#include "hap_depth.h"
#include "reference.h"

namespace lsv {

const double HAP_GONE = 0.35, HAP_KEPT = 0.6, HAP_MIN_FLANK = 3.0;
const int FLANK_NEAR = 100, FLANK_FAR = 600;

struct HapState {
    double ratio = NAN, r1 = NAN, r2 = NAN, f1 = 0, f2 = 0, flank = NAN;
    std::string genotype = "./.";
    bool phased() const { return f1 >= HAP_MIN_FLANK && f2 >= HAP_MIN_FLANK && r1 == r1 && r2 == r2; }
    // haplotype carrying a heterozygous deletion (1/2), 3 for homozygous, 0 if unknown
    int hap() const {
        if (genotype == "1/1") return 3;
        if (genotype == "0/1" && phased()) return r1 <= HAP_GONE ? 1 : 2;
        return 0;
    }
};

// median read depth (MAPQ >= 20) of the 100 bp bins with reads
double expected_depth(const ScanData &data, int depth_bin);

class HapDepth {
public:
    HapDepth(const std::string &bam, const Genome &genome, int min_mapq, double expected);
    std::vector<HapState> deletion_states(const std::string &chrom, const std::vector<std::pair<int64_t, int64_t>> &iv);
    HapState deletion_state(const std::string &chrom, int64_t s, int64_t e) { return deletion_states(chrom, {{s, e}})[0]; }
    double expected;
private:
    std::string bam_;
    const Genome &genome_;
    HapDepthParams params_;
    std::map<std::tuple<std::string, int64_t, int64_t>, HapState> cache_;
    std::mutex m_;
};

}  // namespace lsv
