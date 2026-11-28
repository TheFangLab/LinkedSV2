#include "breakpoints.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

#include "npcompat.h"
#include "reference.h"
#include "util.h"

namespace lsv {

const char *const NODE_E1[4] = {"R_end", "L_end", "L_end", "R_end"};
const char *const NODE_E2[4] = {"R_end", "L_end", "R_end", "L_end"};
const char *const NODE_NAMES[4] = {"33", "55", "53", "35"};

std::string PairedBkCand::output() const {
    return chrm1 + "\t" + std::to_string(start1) + "\t" + std::to_string(end1) + "\t" + chrm2 + "\t" +
           std::to_string(start2) + "\t" + std::to_string(end2) + "\t" + svtype + "\t" + svlength + "\t" + endtype1 +
           "\t" + endtype2 + "\t" + std::to_string(n_supp) + "\t" + fmt("%f", score) + "\t" + info;
}

WeirdIndex::WeirdIndex(const ScanData &d) : data(d) {
    int64_t n = d.frags.size();
    lo_.assign(n, 0);
    hi_.assign(n, 0);
    const Mapped<WeirdRec> &w = d.weird;
    int64_t j = 0;
    for (int64_t f = 0; f < n; ++f) {
        while (j < w.size() && w[j].frag_local < f) ++j;
        lo_[f] = j;
        int64_t k = j;
        while (k < w.size() && w[k].frag_local == f) ++k;
        hi_[f] = k;
        j = k;
    }
}

std::vector<int64_t> WeirdIndex::indices(int64_t fid, int cls) const {
    std::vector<int64_t> out;
    if (fid < 0 || fid >= (int64_t)lo_.size()) return out;
    for (int64_t r = lo_[fid]; r < hi_[fid]; ++r)
        if (data.weird_class[r] == cls) out.push_back(r);
    return out;
}

FragView frag_view(const ScanData &data, const WeirdIndex &wi, int64_t fid) {
    const FragRec &f = data.frags[fid];
    return FragView{fid, f.tid, f.start, f.end, f.bcd, f.num_reads, wi.indices(fid, 0), wi.indices(fid, 1),
                    wi.indices(fid, 2)};
}

bool exist_read_pair_support(const WeirdIndex &wi, const FragView &f1, const FragView &f2, const std::string &e1,
                             const std::string &e2) {
    const std::vector<int64_t> &l1 = e1 == "R_end" ? f1.right : f1.left;
    const std::vector<int64_t> &l2 = e2 == "R_end" ? f2.right : f2.left;
    if (l1.empty() || l2.empty()) return false;
    bool rev1 = e1 == "L_end", rev2 = e2 == "L_end";   // R_end reads must be forward, L_end reads reverse
    const Mapped<WeirdRec> &w = wi.data.weird;
    std::vector<uint64_t> q1, q2;
    for (int64_t i : l1)
        if (((w[i].flag & 0x10) != 0) == rev1) q1.push_back(w[i].qhash);
    for (int64_t i : l2)
        if (((w[i].flag & 0x10) != 0) == rev2) q2.push_back(w[i].qhash);
    if (q1.empty() || q2.empty()) return false;
    std::sort(q2.begin(), q2.end());
    for (uint64_t q : q1)
        if (std::binary_search(q2.begin(), q2.end(), q)) return true;
    return false;
}

namespace {

std::vector<std::vector<NodeRec>> build_and_filter_nodes(const Config &cfg, const Genome &genome, const ScanData &data,
                                                         const GlobalDistribution &gd,
                                                         const std::vector<int64_t> &black_keys, int64_t totals[4]) {
    const Mapped<FragRec> &frags = data.frags;
    int64_t min_len = cfg.is_wgs ? gd.min_frag_length : 0;
    std::vector<NodeFrag> nf;
    for (int64_t i = 0; i < frags.size(); ++i) {
        const FragRec &f = frags[i];
        if ((int64_t)f.end - f.start < min_len) continue;
        if (!data.frag_excluded.empty() && data.frag_excluded[i]) continue;
        NodeFrag x;
        x.bcd = f.bcd;
        x.frag_id = i;
        x.tid = f.tid;
        x.start = f.start;
        x.end = f.end;
        x.pad = 0;
        nf.push_back(x);
    }
    int64_t cell = (int64_t)gd.gap_distance_cutoff + 1;   // '%d' % cutoff, then +1 in remove_sparse_nodes
    LOG_INFO("building fragment-pair nodes from %zu fragments (cell=%lld, min support=%d)", nf.size(), (long long)cell,
             cfg.min_support_fragments());
    NodeResult res;
    build_nodes(nf, genome.lengths, cell, cfg.min_support_fragments(), (int)cfg.max_frags_per_barcode,
                gd.min_frag_length, res);
    std::vector<std::vector<NodeRec>> out(4);
    for (int t = 0; t < 4; ++t) {
        totals[t] = res.total[t];
        int64_t n_black = 0;
        for (const NodeRec &nd : res.nodes[t]) {
            int64_t tid1 = nd.x / FIX_LENGTH, tid2 = nd.y / FIX_LENGTH;
            if (genome.alt_tids.count((int)tid1) || genome.alt_tids.count((int)tid2)) continue;
            if (!black_keys.empty()) {
                int64_t k1 = nd.x - nd.x % 100, k2 = nd.y - nd.y % 100;
                if (std::binary_search(black_keys.begin(), black_keys.end(), k1) ||
                    std::binary_search(black_keys.begin(), black_keys.end(), k2)) {
                    ++n_black;
                    continue;
                }
            }
            out[t].push_back(nd);
        }
        LOG_DEBUG("node%s: %lld nodes in blacklist region", NODE_NAMES[t], (long long)n_black);
        LOG_INFO("node%s: %lld total, %zu dense candidates after filtering", NODE_NAMES[t], (long long)totals[t],
                 out[t].size());
    }
    if (res.skipped_barcodes)
        LOG_WARN("%lld barcode(s) with more than %lld long fragments were skipped in node building",
                 (long long)res.skipped_barcodes, (long long)cfg.max_frags_per_barcode);
    return out;
}

struct UnionFind {
    std::vector<int64_t> p;
    explicit UnionFind(int64_t n) : p(n) { std::iota(p.begin(), p.end(), 0); }
    int64_t find(int64_t x) {
        while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
        return x;
    }
    void unite(int64_t a, int64_t b) {
        a = find(a); b = find(b);
        if (a != b) p[std::max(a, b)] = std::min(a, b);
    }
};

// clusters of nodes (lists of node indices) for one node type, in the order of breakpoints.cluster_nodes:
// contig pairs in sorted order; within a pair nodes sorted by x (stable); Chebyshev neighbours within
// ceil(max_gap) - 1 (cKDTree.query_pairs, p=inf); edges kept when an end has >= min_support - 1 neighbours;
// connected components numbered by their first node (scipy), members in node order
std::vector<std::vector<int64_t>> cluster_nodes(const std::vector<NodeRec> &nodes, double max_gap, int min_support) {
    std::vector<std::vector<int64_t>> clusters;
    if (nodes.empty()) return clusters;
    int64_t r = (int64_t)std::ceil(max_gap) - 1;
    std::map<std::pair<int64_t, int64_t>, std::vector<int64_t>> by_pair;
    for (int64_t i = 0; i < (int64_t)nodes.size(); ++i)
        by_pair[{nodes[i].x / FIX_LENGTH, nodes[i].y / FIX_LENGTH}].push_back(i);
    for (auto &kv : by_pair) {
        std::vector<int64_t> &idx = kv.second;
        std::stable_sort(idx.begin(), idx.end(), [&](int64_t a, int64_t b) { return nodes[a].x < nodes[b].x; });
        int64_t n = (int64_t)idx.size();
        std::vector<std::pair<int64_t, int64_t>> pairs;
        if (n > 1 && r >= 0) {
            int64_t cs = r + 1;
            auto cellof = [&](int64_t v) { return v >= 0 ? v / cs : -((-v + cs - 1) / cs); };
            std::unordered_map<int64_t, std::unordered_map<int64_t, std::vector<int64_t>>> grid;
            for (int64_t k = 0; k < n; ++k) grid[cellof(nodes[idx[k]].x)][cellof(nodes[idx[k]].y)].push_back(k);
            for (int64_t k = 0; k < n; ++k) {
                const NodeRec &a = nodes[idx[k]];
                int64_t cx = cellof(a.x), cy = cellof(a.y);
                for (int64_t dx = -1; dx <= 1; ++dx) {
                    auto gx = grid.find(cx + dx);
                    if (gx == grid.end()) continue;
                    for (int64_t dy = -1; dy <= 1; ++dy) {
                        auto gy = gx->second.find(cy + dy);
                        if (gy == gx->second.end()) continue;
                        for (int64_t j : gy->second) {
                            if (j <= k) continue;
                            const NodeRec &b = nodes[idx[j]];
                            if (std::llabs(a.x - b.x) <= r && std::llabs(a.y - b.y) <= r) pairs.emplace_back(k, j);
                        }
                    }
                }
            }
        }
        std::vector<int64_t> deg(n, 1);
        for (const auto &p : pairs) { deg[p.first]++; deg[p.second]++; }
        UnionFind uf(n);
        for (const auto &p : pairs)
            if (deg[p.first] >= min_support || deg[p.second] >= min_support) uf.unite(p.first, p.second);
        std::unordered_map<int64_t, int64_t> label;
        std::vector<std::vector<int64_t>> comps;
        for (int64_t k = 0; k < n; ++k) {
            int64_t root = uf.find(k);
            auto it = label.find(root);
            if (it == label.end()) { it = label.emplace(root, (int64_t)comps.size()).first; comps.emplace_back(); }
            comps[it->second].push_back(k);
        }
        for (const auto &c : comps) {
            if ((int64_t)c.size() < min_support) continue;
            std::vector<int64_t> members;
            for (int64_t k : c) members.push_back(idx[k]);
            clusters.push_back(std::move(members));
        }
    }
    return clusters;
}

}  // namespace

std::pair<BkScore, BkScore> predict_breakpoint_position(const GlobalDistribution &gd, const std::vector<FragView> &with1,
                                                        const std::vector<FragView> &with2,
                                                        const std::vector<FragView> &wo1,
                                                        const std::vector<FragView> &wo2, const std::string &e1,
                                                        const std::string &e2, int bin_size) {
    auto ends = [](const std::vector<FragView> &lst, const std::string &which) {
        std::vector<int64_t> v;
        for (const auto &f : lst) v.push_back(which == "R_end" ? f.key_end() : f.key_start());
        return v;
    };
    std::vector<int64_t> x_pe = ends(with1, e1), y_pe = ends(with2, e2);
    std::vector<int64_t> xR = ends(wo1, "R_end"), xL = ends(wo1, "L_end"), yR = ends(wo2, "R_end"), yL = ends(wo2, "L_end");
    double mean_gap = 1.0 / gd.read_per_bp_genome;
    BkScore res[2];
    for (int side = 0; side < 2; ++side) {
        const std::string &et = side == 0 ? e1 : e2;
        const std::vector<int64_t> &pe = side == 0 ? x_pe : y_pe;
        const std::vector<int64_t> &R = side == 0 ? xR : yR;
        const std::vector<int64_t> &L = side == 0 ? xL : yL;
        std::vector<int64_t> total = et == "R_end" ? R : L;
        total.insert(total.end(), pe.begin(), pe.end());
        int64_t lo = *std::min_element(total.begin(), total.end()) - 1000;
        int64_t hi = *std::max_element(total.begin(), total.end()) + 1000;
        // with read-pair support
        const double max_score = 5.0;
        double pe_gap = std::log(0.01) / std::log(1 - 1.0 / 200.0);
        pe_gap = std::min(std::max(pe_gap, 200.0), 600.0);
        // without
        double p = 1.0 / mean_gap;
        double wo_gap = std::log(0.01) / std::log(1 - p);
        std::vector<double> s;
        int64_t best_i = -1;
        double best = 0;
        BkScore cur, out{};
        for (int64_t g = lo, i = 0; g < hi; g += bin_size, ++i) {
            cur = BkScore{g, 0, 0, 0, 0, 0, 0, 0, 0};
            if (!pe.empty()) {
                s.assign(pe.size(), 0.0);
                for (size_t k = 0; k < pe.size(); ++k) {
                    double gap = (double)(et == "R_end" ? g - pe[k] : pe[k] - g);
                    s[k] = gap > pe_gap ? 0.0
                           : gap >= 0 ? (pe_gap - gap) / pe_gap * max_score
                           : gap >= -100.0 ? max_score / 100.0 * gap + max_score : 0.0;
                    if (s[k] > 0) cur.pe_n++;
                }
                cur.pe = np::sum(s);
            }
            if (!R.empty()) {
                auto conv = [&](double gap) {
                    return gap > wo_gap ? 0.0
                           : gap >= 0 ? (wo_gap - gap) / wo_gap
                           : gap >= -200.0 ? 1.0 / 200.0 * gap + 1.0 : 0.0;
                };
                s.assign(R.size(), 0.0);
                for (size_t k = 0; k < R.size(); ++k) {
                    s[k] = conv((double)(g - R[k]));
                    if (s[k] > 0) cur.rn++;
                }
                cur.r = np::sum(s);
                s.assign(L.size(), 0.0);
                for (size_t k = 0; k < L.size(); ++k) {
                    s[k] = conv((double)(L[k] - g));
                    if (s[k] > 0) cur.ln++;
                }
                cur.l = np::sum(s);
            }
            double tot = cur.pe + cur.r + cur.l;
            if (best_i < 0 || tot > best) {   // np.argmax: first maximum
                best_i = i;
                best = tot;
                out = cur;
                out.total = tot;
                out.n = cur.pe_n + cur.rn + cur.ln;
            }
        }
        res[side] = out;
    }
    return {res[0], res[1]};
}

BreakpointResult find_paired_breakpoints(const Config &cfg, const Genome &genome, const GlobalDistribution &gd,
                                         const ScanData &data, const std::vector<int64_t> &black_keys,
                                         const WeirdIndex &wi, BarcodeNamer &bcd_names) {
    BreakpointResult out;
    std::vector<std::vector<NodeRec>> nodes = build_and_filter_nodes(cfg, genome, data, gd, black_keys, out.node_totals);
    for (int t = 0; t < 4; ++t) {
        std::string e1 = NODE_E1[t], e2 = NODE_E2[t];
        auto clusters = cluster_nodes(nodes[t], gd.gap_distance_cutoff, cfg.min_support_fragments());
        LOG_INFO("node%s: %zu clusters", NODE_NAMES[t], clusters.size());
        for (const auto &members : clusters) {
            std::vector<FragView> f1, f2;
            for (int64_t m : members) {
                f1.push_back(frag_view(data, wi, nodes[t][m].fid1));
                f2.push_back(frag_view(data, wi, nodes[t][m].fid2));
            }
            std::vector<std::string> supp;
            std::set<uint64_t> seen;
            for (const auto &f : f1)
                if (seen.insert(f.bcd).second) supp.push_back(bcd_names(f.bcd));
            std::string supp_s;
            for (const auto &b : supp) supp_s += b + "|";
            std::vector<FragView> w1, w2, o1, o2;
            for (size_t k = 0; k < f1.size(); ++k) {
                if (exist_read_pair_support(wi, f1[k], f2[k], e1, e2)) { w1.push_back(f1[k]); w2.push_back(f2[k]); }
                else { o1.push_back(f1[k]); o2.push_back(f2[k]); }
            }
            auto xy = predict_breakpoint_position(gd, w1, w2, o1, o2, e1, e2);
            const BkScore &x = xy.first, &y = xy.second;
            int64_t xtid = x.bk / FIX_LENGTH, xstart = x.bk % FIX_LENGTH;
            int64_t ytid = y.bk / FIX_LENGTH, ystart = y.bk % FIX_LENGTH;
            PairedBkCand c;
            c.chrm1 = genome.names[xtid];
            c.start1 = xstart;
            c.end1 = xstart + 1;
            c.chrm2 = genome.names[ytid];
            c.start2 = ystart;
            c.end2 = ystart + 1;
            c.svtype = "UNK";
            c.svlength = xtid == ytid ? std::to_string(std::llabs(ystart - xstart)) : "NA";
            c.endtype1 = e1;
            c.endtype2 = e2;
            c.n_supp = std::min(x.n, y.n);
            c.score = x.total + y.total;
            c.info = fmt("x_total_score=%.2f;x_total_n_supp=%lld;x_withpe_score=%.2f;x_withpe_n_supp=%lld;"
                         "x_withoutpe_R_score=%.2f;x_withoutpe_L_score=%.2f;x_withoutpe_n_R_supp=%lld;"
                         "x_withoutpe_n_L_supp=%lld;", x.total, (long long)x.n, x.pe, (long long)x.pe_n, x.r, x.l,
                         (long long)x.rn, (long long)x.ln) +
                     fmt("y_total_score=%.2f;y_total_n_supp=%lld;y_withpe_score=%.2f;y_withpe_n_supp=%lld;"
                         "y_withoutpe_R_score=%.2f;y_withoutpe_L_score=%.2f;y_withoutpe_n_R_supp=%lld;"
                         "y_withoutpe_n_L_supp=%lld;", y.total, (long long)y.n, y.pe, (long long)y.pe_n, y.r, y.l,
                         (long long)y.rn, (long long)y.ln) +
                     fmt("x_num_supp_frm_withpe=%zu;x_num_supp_frm_withoutpe=%zu;y_num_supp_frm_withpe=%zu;"
                         "y_num_supp_frm_withoutpe=%zu;supp_bcd=", w1.size(), o1.size(), w2.size(), o2.size()) +
                     supp_s;
            out.cands.push_back(std::move(c));
        }
    }
    return out;
}

}  // namespace lsv
