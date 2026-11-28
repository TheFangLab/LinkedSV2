#include "nodes.h"

#include <algorithm>
#include <stdexcept>
#include <string>
#include <unordered_set>

namespace lsv {

static const int64_t FIX_LENGTH = 10000000000LL;

namespace {

struct Packer {
    int tid_bits = 0, bin_bits = 0;
    std::vector<int32_t> tid_map;   // tid -> compact index
    uint64_t pack(int t1, int t2, int64_t i1, int64_t i2) const
    {
        uint64_t k = (uint64_t)tid_map[t1];
        k = (k << tid_bits) | (uint64_t)tid_map[t2];
        k = (k << bin_bits) | (uint64_t)i1;
        k = (k << bin_bits) | (uint64_t)i2;
        return k;
    }
};

static int bits_for(uint64_t n)
{
    int b = 1;
    while ((1ULL << b) < n) ++b;
    return b;
}

// endpoint selection per node type: 0=33 (end,end) 1=55 (start,start) 2=53 (start,end) 3=35 (end,start)
static inline void endpoints(int type, const NodeFrag &a, const NodeFrag &b, int32_t &p1, int32_t &p2)
{
    switch (type) {
        case 0: p1 = a.end; p2 = b.end; break;
        case 1: p1 = a.start; p2 = b.start; break;
        case 2: p1 = a.start; p2 = b.end; break;
        default: p1 = a.end; p2 = b.start; break;
    }
}

} // namespace

void build_nodes(std::vector<NodeFrag> &frags, const std::vector<int64_t> &lens, int64_t cell,
                 int min_support, int max_per_bcd, int64_t min_len_sum, NodeResult &out)
{
    if (cell < 1) throw std::invalid_argument("cell size must be >= 1");
    std::stable_sort(frags.begin(), frags.end(), [](const NodeFrag &a, const NodeFrag &b) {
        if (a.bcd != b.bcd) return a.bcd < b.bcd;
        if (a.tid != b.tid) return a.tid < b.tid;
        return a.start < b.start;
    });
    // barcode groups
    std::vector<size_t> grp;
    for (size_t i = 0; i < frags.size(); ++i)
        if (i == 0 || frags[i].bcd != frags[i - 1].bcd) grp.push_back(i);
    grp.push_back(frags.size());

    // key packing
    Packer pk;
    int max_tid = -1;
    for (auto &f : frags) {
        if (f.tid < 0 || (size_t)f.tid >= lens.size()) throw std::invalid_argument("fragment tid out of range");
        max_tid = std::max(max_tid, f.tid);
    }
    pk.tid_map.assign(lens.size(), -1);
    int n_used = 0;
    std::vector<char> used(lens.size(), 0);
    for (auto &f : frags) used[f.tid] = 1;
    int64_t max_bins = 1;
    for (size_t t = 0; t < lens.size(); ++t) {
        if (!used[t]) continue;
        pk.tid_map[t] = n_used++;
        max_bins = std::max<int64_t>(max_bins, lens[t] / cell + 1);
    }
    pk.tid_bits = bits_for((uint64_t)std::max(n_used, 2));
    pk.bin_bits = bits_for((uint64_t)max_bins + 2);
    if (2 * pk.tid_bits + 2 * pk.bin_bits > 64)
        throw std::runtime_error("too many contigs / bins for node key packing (" + std::to_string(n_used) +
                                 " contigs, " + std::to_string(max_bins) + " bins)");

    auto nbin = [&](int tid) -> int64_t { return lens[tid] / cell + 1; };

    for (int type = 0; type < 4; ++type) {
        // ---- pass 1: collect cell keys of all nodes
        std::vector<uint64_t> keys;
        for (size_t g = 0; g + 1 < grp.size(); ++g) {
            size_t lo = grp[g], hi = grp[g + 1];
            size_t k = hi - lo;
            if (max_per_bcd > 0 && (int64_t)k > max_per_bcd) { if (type == 0) out.skipped_barcodes++; continue; }
            for (size_t i = lo; i < hi; ++i) {
                for (size_t j = i + 1; j < hi; ++j) {
                    if ((int64_t)(frags[i].end - frags[i].start) + (frags[j].end - frags[j].start) < min_len_sum) continue;
                    int32_t p1, p2;
                    endpoints(type, frags[i], frags[j], p1, p2);
                    out.total[type]++;
                    int64_t i1 = p1 / cell, i2 = p2 / cell;
                    if (i1 >= nbin(frags[i].tid) || i2 >= nbin(frags[j].tid) || i1 < 0 || i2 < 0) continue;
                    keys.push_back(pk.pack(frags[i].tid, frags[j].tid, i1, i2));
                }
            }
        }
        std::sort(keys.begin(), keys.end());
        // run-length encode
        std::vector<uint64_t> cells;
        std::vector<int32_t> counts;
        for (size_t i = 0; i < keys.size();) {
            size_t j = i;
            while (j < keys.size() && keys[j] == keys[i]) ++j;
            cells.push_back(keys[i]);
            counts.push_back((int32_t)(j - i));
            i = j;
        }
        std::vector<uint64_t>().swap(keys);

        // ---- 3x3 neighbourhood sums with three monotone pointers per row offset
        const uint64_t bin_mask = (1ULL << pk.bin_bits) - 1;
        std::unordered_set<uint64_t> dense;
        size_t ptr[3] = {0, 0, 0};
        for (size_t c = 0; c < cells.size(); ++c) {
            uint64_t key = cells[c];
            uint64_t i2 = key & bin_mask;
            uint64_t i1 = (key >> pk.bin_bits) & bin_mask;
            uint64_t tp = key >> (2 * pk.bin_bits);
            int64_t sum = 0;
            for (int d = -1; d <= 1; ++d) {
                int64_t r = (int64_t)i1 + d;
                if (r < 0) continue;
                int64_t c0 = (int64_t)i2 - 1;
                if (c0 < 0) c0 = 0;
                uint64_t lo_key = (((tp << pk.bin_bits) | (uint64_t)r) << pk.bin_bits) | (uint64_t)c0;
                uint64_t hi_key = (((tp << pk.bin_bits) | (uint64_t)r) << pk.bin_bits) | (uint64_t)(i2 + 1);
                size_t &p = ptr[d + 1];
                while (p < cells.size() && cells[p] < lo_key) ++p;
                for (size_t q = p; q < cells.size() && cells[q] <= hi_key; ++q) sum += counts[q];
            }
            if (sum > min_support) dense.insert(key);
        }
        std::vector<uint64_t>().swap(cells);
        std::vector<int32_t>().swap(counts);

        // ---- pass 2: emit nodes in dense cells, excluding first/last cells (original behaviour)
        if (dense.empty()) continue;
        for (size_t g = 0; g + 1 < grp.size(); ++g) {
            size_t lo = grp[g], hi = grp[g + 1];
            if (max_per_bcd > 0 && (int64_t)(hi - lo) > max_per_bcd) continue;
            for (size_t i = lo; i < hi; ++i) {
                for (size_t j = i + 1; j < hi; ++j) {
                    if ((int64_t)(frags[i].end - frags[i].start) + (frags[j].end - frags[j].start) < min_len_sum) continue;
                    int32_t p1, p2;
                    endpoints(type, frags[i], frags[j], p1, p2);
                    int64_t i1 = p1 / cell, i2 = p2 / cell;
                    int64_t nb1 = nbin(frags[i].tid), nb2 = nbin(frags[j].tid);
                    if (i1 <= 0 || i1 + 1 >= nb1 || i2 <= 0 || i2 + 1 >= nb2) continue;
                    if (!dense.count(pk.pack(frags[i].tid, frags[j].tid, i1, i2))) continue;
                    NodeRec n;
                    n.x = (int64_t)frags[i].tid * FIX_LENGTH + p1;
                    n.y = (int64_t)frags[j].tid * FIX_LENGTH + p2;
                    n.fid1 = frags[i].frag_id;
                    n.fid2 = frags[j].frag_id;
                    out.nodes[type].push_back(n);
                }
            }
        }
    }
}

} // namespace lsv
