// Decreased barcode overlap (DBO) between twin windows (port of dbo.py).
#pragma once
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "bamscan.h"
#include "config.h"

namespace lsv {

struct TwinWindows {
    const int32_t *m1 = nullptr, *m2 = nullptr, *m0 = nullptr;   // views of the scan bins
    int64_t n = 0;
    std::vector<double> c1, c2;      // high-quality centroids of window 1 / 2 (-1 = invalid)
    std::vector<int32_t> predicted;
    std::vector<float> emp_logp;
    std::vector<double> logp;        // -log10(p) == DBO score used downstream
};
using TwinMap = std::map<int, TwinWindows>;

// read-depth tables as in *.read_depth.txt: (high-quality depth, total depth) per bin
struct DepthTable { std::vector<double> hi, tot; };
std::map<int, DepthTable> read_depth_tables(const ScanData &data, int bin_size);

TwinMap build_twin_windows(const Config &cfg, const ScanData &data);
// fits the expected-overlap model and fills predicted / p-values; returns the model as (name, value) pairs
// returns the model parameters as (name, JSON value) pairs for the run summary
std::vector<std::pair<std::string, std::string>> compute_dbo_scores(const Config &cfg, TwinMap &tw);
void write_bcd13(const std::string &path, const TwinMap &tw, int win, int bin_size);
double dbo_score(const TwinMap &tw, int tid, int64_t pos, int bin_size);

// numpy's np.round(x, decimals): multiply, round half to even, divide
inline double np_round(double x, int decimals) {
    double f = 1;
    for (int i = 0; i < decimals; ++i) f *= 10;
    return std::nearbyint(x * f) / f;
}

}  // namespace lsv
