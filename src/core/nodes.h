// Fragment-pair "node" generation and sparse-node removal.
//
// Original LinkedSV (find_paired_bk.py + remove_sparse_nodes.cpp) wrote every
// pair of long fragments sharing a barcode to four text files (node33, node55,
// node53, node35), then re-read each file and kept nodes whose 3x3
// neighbourhood of (distance_limit+1)-sized grid cells holds more than
// `min_support` nodes.  This kernel computes the identical result without
// materialising the node files: pass 1 counts nodes per grid cell (sorted
// compact keys), a linear sweep computes 3x3 neighbourhood sums, and pass 2
// regenerates the pairs and emits only nodes in dense cells.
#ifndef LINKEDSV_NODES_H
#define LINKEDSV_NODES_H

#include <stdint.h>
#include <vector>

namespace lsv {

#pragma pack(push, 8)
struct NodeFrag {           // input: one fragment (sorted by bcd, then tid/start)
    uint64_t bcd;
    int64_t frag_id;
    int32_t tid, start, end, pad;
};
struct NodeRec {            // output node: keys are tid * 1e10 + pos
    int64_t x, y, fid1, fid2;
};
#pragma pack(pop)

struct NodeResult {
    std::vector<NodeRec> nodes[4];  // 0: 33 (R,R)  1: 55 (L,L)  2: 53 (L,R)  3: 35 (R,L)
    int64_t total[4] = {0, 0, 0, 0};
    int64_t skipped_barcodes = 0;
};

// cell: grid cell size (= int(gap_distance_cutoff) + 1)
// min_support: keep nodes whose 3x3 neighbourhood count is > min_support
// max_frags_per_barcode: skip barcodes with more long fragments (0 = no limit)
// min_len_sum: skip pairs whose summed fragment length is below this value
void build_nodes(std::vector<NodeFrag> &frags, const std::vector<int64_t> &contig_lengths,
                 int64_t cell, int min_support, int max_frags_per_barcode, int64_t min_len_sum,
                 NodeResult &out);

} // namespace lsv
#endif
