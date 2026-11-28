// Fragment (molecule) statistics and the bcd22 fragment file (port of fragments.py).
#pragma once
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "bamscan.h"
#include "config.h"

namespace lsv {

GlobalDistribution estimate_global_distribution(const Config &cfg, const Genome &genome, const ScanData &data,
                                                int64_t fai_genome_length);
void write_bcd22(const std::string &path, const ScanData &data);

inline int64_t key_start(const FragRec &f) { return (int64_t)f.tid * 10000000000LL + f.start; }
inline int64_t key_end(const FragRec &f) { return (int64_t)f.tid * 10000000000LL + f.end; }

// barcode key -> string, decoded on demand and cached
class BarcodeNamer {
public:
    explicit BarcodeNamer(const std::unordered_map<uint64_t, std::string> &odd) : odd_(odd) {}
    const std::string &operator()(uint64_t key);
private:
    const std::unordered_map<uint64_t, std::string> &odd_;
    std::unordered_map<uint64_t, std::string> cache_;
};

}  // namespace lsv
