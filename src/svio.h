// VCF summary of all calls, with duplicates across callers collapsed (port of svio.py).
#pragma once
#include <string>
#include <vector>

#include "haplotypes.h"
#include "reference.h"

namespace lsv {

struct BedpeCall {
    std::string chrom1;
    int64_t start1;
    std::string chrom2;
    int64_t start2;
    std::string svtype, svid, svlen, qual, filt, info, source;
};

std::vector<BedpeCall> read_bedpe(const std::string &path, const std::string &source);
int64_t write_vcf(const std::string &path, const std::string &sample, const Genome &genome, const Reference &ref,
                  const std::vector<BedpeCall> &calls, const std::string &version, const std::string &command,
                  HapDepth *hap_depth, bool collapse = true);

}  // namespace lsv
