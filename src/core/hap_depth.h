// Per-haplotype read depth of deletion intervals and genotypes (see hap_depth.cpp).
#pragma once
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

struct HapDepthParams {
    int min_mapq = 20;
    long near = 100, far = 600;
    double gone = 0.35, kept = 0.6, min_flank = 3.0, expected = 0.0;
};

struct HapStateRec {
    double ratio = 0, r1 = 0, r2 = 0, f1 = 0, f2 = 0, flank = 0;
    bool phased = false;
    std::string genotype;
    int hap = 0;
};

void hap_depth_states(const std::string &bam, int tid, const std::vector<std::pair<int64_t, int64_t>> &intervals,
                      const HapDepthParams &p, std::vector<HapStateRec> &out);
void hap_genotype(HapStateRec &st, const HapDepthParams &p);
