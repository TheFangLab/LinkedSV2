// Per-sample barcode hubs: 2 kb windows of extreme read depth (port of hubs.py).
#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "bamscan.h"

namespace lsv {

struct Hubs {
    std::map<int, std::vector<std::pair<int64_t, int64_t>>> regions;   // tid -> sorted disjoint [start, end)
    std::map<int, std::vector<double>> ratios;                         // tid -> max depth ratio per region
    double median_depth = 0.0, ratio = 0.0;
    int64_t n() const;
    int64_t total_bp() const;
    bool contains(int tid, int64_t pos) const;
    int64_t overlap(int tid, int64_t start, int64_t end) const;   // bases of [start, end) inside hubs
    std::vector<int64_t> bin_keys(int bin_size = 100) const;
    void write_bed(const std::string &path, const std::vector<std::string> &names) const;
};

Hubs detect_hubs(const ScanData &data, int depth_bin, double ratio);
std::vector<uint8_t> hub_fragments(const Mapped<FragRec> &frags, const Hubs &hubs, double min_fraction = 0.5);
bool in_hub(const Hubs &hubs, const std::unordered_map<std::string, int> &name2tid, const std::string &chrom,
            int64_t pos);
void log_hubs(const Hubs &hubs, const std::vector<std::string> &names);

}  // namespace lsv
