// Paired breakpoint candidates from fragment endpoints (port of breakpoints.py / find_paired_bk.py).
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "bamscan.h"
#include "config.h"
#include "fragments.h"
#include "nodes.h"

namespace lsv {

extern const char *const NODE_E1[4];
extern const char *const NODE_E2[4];
extern const char *const NODE_NAMES[4];

struct PairedBkCand {
    std::string chrm1;
    int64_t start1, end1;
    std::string chrm2;
    int64_t start2, end2;
    std::string svtype, svlength, endtype1, endtype2;
    int64_t n_supp;
    double score;
    std::string info;
    std::string output() const;
};

// discordant reads at fragment ends (left / right / other)
class WeirdIndex {
public:
    explicit WeirdIndex(const ScanData &d);
    std::vector<int64_t> indices(int64_t fid, int cls) const;
    const ScanData &data;
private:
    std::vector<int64_t> lo_, hi_;
};

struct FragView {
    int64_t frag_id;
    int tid;
    int64_t start, end;
    uint64_t bcd;
    int num_reads;
    std::vector<int64_t> left, right, other;   // indices into the weird-read records
    int64_t length() const { return end - start; }
    int64_t key_start() const { return (int64_t)tid * 10000000000LL + start; }
    int64_t key_end() const { return (int64_t)tid * 10000000000LL + end; }
};

FragView frag_view(const ScanData &data, const WeirdIndex &wi, int64_t fid);
bool exist_read_pair_support(const WeirdIndex &wi, const FragView &f1, const FragView &f2, const std::string &e1,
                             const std::string &e2);

struct BkScore {   // predicted breakpoint of one side
    int64_t bk;
    double total;
    int64_t n;
    double pe;
    int64_t pe_n;
    double r, l;
    int64_t rn, ln;
};
std::pair<BkScore, BkScore> predict_breakpoint_position(const GlobalDistribution &gd, const std::vector<FragView> &with1,
                                                        const std::vector<FragView> &with2,
                                                        const std::vector<FragView> &wo1,
                                                        const std::vector<FragView> &wo2, const std::string &e1,
                                                        const std::string &e2, int bin_size = 50);

struct BreakpointResult {
    std::vector<PairedBkCand> cands;
    int64_t node_totals[4] = {0, 0, 0, 0};
};
BreakpointResult find_paired_breakpoints(const Config &cfg, const Genome &genome, const GlobalDistribution &gd,
                                         const ScanData &data, const std::vector<int64_t> &black_keys,
                                         const WeirdIndex &wi, BarcodeNamer &bcd_names);

}  // namespace lsv
