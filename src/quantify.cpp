#include "quantify.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

#include "npcompat.h"
#include "reference.h"
#include "scistats.h"
#include "util.h"

namespace lsv {

namespace {

const double LOG10 = std::log(10.0);

std::string ff(double v) { return fmt("%f", v); }

// fragments overlapping candidate regions, sorted by start key and by end key
struct FragmentIndex {
    const ScanData &data;
    const WeirdIndex &wi;
    std::vector<int64_t> by_start, by_end;
    std::vector<int64_t> start_keys, end_keys;
    std::unordered_map<int64_t, FragView> cache;

    FragmentIndex(const ScanData &d, const WeirdIndex &w, const std::vector<int64_t> &sel) : data(d), wi(w) {
        auto key = [&](int64_t i, bool start) {
            const FragRec &f = d.frags[i];
            return (int64_t)f.tid * FIX_LENGTH + (start ? f.start : f.end);
        };
        by_start = sel;
        std::stable_sort(by_start.begin(), by_start.end(), [&](int64_t a, int64_t b) { return key(a, true) < key(b, true); });
        by_end = sel;
        std::stable_sort(by_end.begin(), by_end.end(), [&](int64_t a, int64_t b) { return key(a, false) < key(b, false); });
        for (int64_t i : by_start) start_keys.push_back(key(i, true));
        for (int64_t i : by_end) end_keys.push_back(key(i, false));
    }

    const FragView &view(int64_t fid) {
        auto it = cache.find(fid);
        if (it == cache.end()) it = cache.emplace(fid, frag_view(data, wi, fid)).first;
        return it->second;
    }

    // keys are compared as float64, as numpy's searchsorted of an int64 array with a float bound
    std::vector<FragView> region(int tid, double start, double end, const std::string &endtype) {
        double lo_k = (double)((int64_t)tid * FIX_LENGTH) + start, hi_k = (double)((int64_t)tid * FIX_LENGTH) + end;
        const std::vector<int64_t> &keys = endtype == "L_end" ? start_keys : end_keys;
        const std::vector<int64_t> &ids = endtype == "L_end" ? by_start : by_end;
        size_t a = std::lower_bound(keys.begin(), keys.end(), lo_k, [](int64_t k, double v) { return (double)k < v; }) -
                   keys.begin();
        size_t b = std::upper_bound(keys.begin(), keys.end(), hi_k, [](double v, int64_t k) { return v < (double)k; }) -
                   keys.begin();
        std::vector<FragView> out;
        for (size_t i = a; i < b; ++i) out.push_back(view(ids[i]));
        return out;
    }
};

std::vector<std::pair<double, double>> merge_regions(std::vector<std::pair<double, double>> regions) {
    std::vector<std::pair<double, double>> out;
    if (regions.empty()) return out;
    std::stable_sort(regions.begin(), regions.end(),
                     [](const std::pair<double, double> &a, const std::pair<double, double> &b) { return a.first < b.first; });
    out.push_back(regions[0]);
    for (size_t i = 1; i < regions.size(); ++i) {
        if (regions[i].first <= out.back().second) out.back().second = regions[i].second;   // the original replaces
        else out.push_back(regions[i]);
    }
    return out;
}

bool in_regions(int64_t key, const std::vector<std::pair<double, double>> &reg) {
    if (reg.empty()) return false;
    double k = (double)key;
    int64_t i = (int64_t)(std::upper_bound(reg.begin(), reg.end(), k,
                                           [](double v, const std::pair<double, double> &r) { return v < r.first; }) -
                          reg.begin()) - 1;
    if (i < 0) return false;
    return k >= reg[i].first && k <= reg[i].second;
}

void shared_fragments(const std::vector<FragView> &l1, const std::vector<FragView> &l2, std::vector<FragView> &s1,
                      std::vector<FragView> &s2, std::vector<FragView> &same) {
    std::unordered_set<int64_t> ids1, ids2, shared_ids;
    std::unordered_set<uint64_t> b1, b2, shared_bcd;
    for (const auto &f : l1) { ids1.insert(f.frag_id); b1.insert(f.bcd); }
    for (const auto &f : l2) { ids2.insert(f.frag_id); b2.insert(f.bcd); }
    for (auto x : ids1)
        if (ids2.count(x)) shared_ids.insert(x);
    for (auto x : b1)
        if (b2.count(x)) shared_bcd.insert(x);
    for (const auto &f : l1)
        if (shared_ids.count(f.frag_id)) same.push_back(f);
    // per barcode the fragment with most reads (dict insertion order of the first fragment of the barcode)
    std::vector<uint64_t> order1, order2;
    std::unordered_map<uint64_t, const FragView *> d1, d2;
    for (int k = 0; k < 2; ++k) {
        const std::vector<FragView> &lst = k == 0 ? l1 : l2;
        auto &d = k == 0 ? d1 : d2;
        auto &order = k == 0 ? order1 : order2;
        for (const auto &f : lst) {
            if (!shared_bcd.count(f.bcd) || shared_ids.count(f.frag_id)) continue;
            auto it = d.find(f.bcd);
            if (it != d.end()) {
                if (f.num_reads > it->second->num_reads) it->second = &f;
            } else {
                d[f.bcd] = &f;
                order.push_back(f.bcd);
            }
        }
    }
    for (uint64_t b : order1) {
        auto it = d2.find(b);
        if (it != d2.end()) {
            s1.push_back(*d1[b]);
            s2.push_back(*it->second);
        }
    }
}

void split_same_fragments(const ScanData &data, const WeirdIndex &wi, const GlobalDistribution &gd,
                          const std::vector<FragView> &same, std::vector<FragView> &out1, std::vector<FragView> &out2) {
    double cutoff = gd.gap_distance950;
    const Mapped<WeirdRec> &w = wi.data.weird;
    for (const auto &v : same) {
        if (v.num_reads < 3) continue;
        const FragRec &r = data.frags[v.frag_id];
        if (!((double)r.split_gap > cutoff)) continue;
        int64_t end1 = r.split_end1, start2 = r.split_start2, n1 = r.split_n1;
        std::vector<int64_t> right1, left2, other1, other2;
        for (int64_t i : v.other) {
            int64_t rs = w[i].start, re = w[i].end;
            bool rev = w[i].flag & 0x10;
            if (end1 - rs < 400 && end1 - re >= 0 && !rev) right1.push_back(i);
            else if (re - start2 < 400 && rs - start2 >= 0 && rev) left2.push_back(i);
            else if (end1 - re < 0) other2.push_back(i);
            else if (rs - start2 < 0) other1.push_back(i);
        }
        out1.push_back(FragView{v.frag_id + 1000000000000LL, v.tid, v.start, end1, v.bcd, (int)n1, v.left, right1, other1});
        out2.push_back(FragView{v.frag_id + 2000000000000LL, v.tid, start2, v.end, v.bcd, (int)(v.num_reads - n1), left2,
                                v.right, other2});
    }
}

// mean of an integer list as numpy computes it (exact sum: the values are integers < 2^53)
double int_mean(const std::vector<int64_t> &v) {
    double s = 0;
    for (auto x : v) s += (double)x;
    return s / (double)v.size();
}

double cal_logp_gap_distance(const GlobalDistribution &gd, const std::vector<int64_t> &lengths, double read_per_bp) {
    if (lengths.empty()) return 0.0;
    int64_t n = (int64_t)lengths.size();
    double m = int_mean(lengths);
    double logp = gamma_logsf(m * n, (double)n, 1.0 / read_per_bp) / LOG10;
    if (logp == -INFINITY) logp = -10000000;
    int64_t n_compare = gd.num_reads_genome / n;   // Python 2 integer division
    return n_compare > 0 ? logp + std::log10((double)n_compare) : logp;
}

double cal_logp_fragment_length(const GlobalDistribution &gd, const std::vector<int64_t> &lengths) {
    int64_t n = (int64_t)lengths.size();
    double m = int_mean(lengths);
    double logp = gamma_logsf(m * n, (double)n, 1.0 / gd.fragment_length_lmda) / LOG10;
    if (logp == -INFINITY) logp = -10000000;
    int64_t n_compare = gd.total_num_fragment / n;   // Python 2 integer division
    return n_compare > 0 ? logp + std::log10((double)n_compare) : logp;
}

bool g_warned = false;

double estimate_breakpoint_logp(const GlobalDistribution &gd, std::vector<int64_t> positions) {
    double p_nonbk = gd.gap_distance750 / gd.median_fragment_length;
    double p_bk = 0.75;
    std::sort(positions.begin(), positions.end());
    size_t n = positions.size();
    double med = n % 2 ? (double)positions[n / 2] : ((double)positions[n / 2 - 1] + (double)positions[n / 2]) / 2.0;
    double half = gd.gap_distance750 / 2.0;
    int64_t n_in = 0;
    for (auto p : positions)
        if (std::fabs((double)p - med) <= half) ++n_in;
    int64_t n_out = (int64_t)n - n_in;
    p_bk = std::max(p_bk, 1e-100);
    p_nonbk = std::max(p_nonbk, 1e-100);
    if (p_nonbk > p_bk) {
        p_nonbk = p_bk;
        if (!g_warned) {
            LOG_WARN("median fragment length is too small or gap distance is too large");
            g_warned = true;
        }
    }
    double lbk = n_in * std::log10(p_bk) + n_out * std::log10(1.0 - p_bk);
    double lnon = n_in * std::log10(p_nonbk) + (p_nonbk < 1 ? n_out * std::log10(1.0 - p_nonbk) : 0.0);
    return lbk - lnon;
}

double median_of(std::vector<int64_t> v) {
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return n % 2 ? (double)v[n / 2] : ((double)v[n / 2 - 1] + (double)v[n / 2]) / 2.0;
}

}  // namespace

std::string QuantifiedCand::output() const {
    return chrm1 + "\t" + std::to_string(start1) + "\t" + std::to_string(end1) + "\t" + chrm2 + "\t" +
           std::to_string(start2) + "\t" + std::to_string(end2) + "\t" + svtype + "\t" + svlength + "\t" +
           std::to_string(num_fragment_support) + "\t" + endtype1 + "\t" + endtype2 + "\t" + ff(score) + "\t" +
           ff(logp_nosv_one_mol) + "\t" + ff(logp_nosv_two_mol) + "\t" + ff(logp_sv_one_mol) + "\t" +
           ff(logp_sv_two_mol) + "\t" + ff(dbo_score1) + "\t" + ff(dbo_score2) + "\t" + ff(type_score) + "\t" +
           ff(endtype1_logp) + "\t" + ff(endtype2_logp) + "\t" + ff(start1_logp) + "\t" + ff(end1_logp) + "\t" +
           ff(start2_logp) + "\t" + ff(end2_logp) + "\t" + support_frm_ids1 + "\t" + support_frm_ids2 + "\t" +
           support_barcodes + "\t" + std::to_string(tid1) + "\t" + std::to_string(tid2) + "\t" +
           std::to_string(n_readpair_support);
}

std::string QuantifiedCand::output_core() const {
    return chrm1 + "\t" + std::to_string(start1) + "\t" + std::to_string(end1) + "\t" + chrm2 + "\t" +
           std::to_string(start2) + "\t" + std::to_string(end2) + "\t" + svtype + "\t" + svlength + "\t" +
           std::to_string(num_fragment_support) + "\t" + std::to_string(n_readpair_support) + "\t" + endtype1 + "\t" +
           endtype2 + "\t" + ff(score) + "\t" + ff(dbo_score1) + "\t" + ff(dbo_score2) + "\t" + support_barcodes;
}

std::set<int64_t> QuantifiedCand::all_frm_ids() const {
    std::set<int64_t> s;
    for (const std::string *x : {&support_frm_ids1, &support_frm_ids2})
        for (const auto &v : split(*x, ','))
            if (!v.empty()) s.insert(std::stoll(v));
    return s;
}

std::vector<QuantifiedCand> quantify_candidates(const Config &cfg, const Genome &genome, const GlobalDistribution &gd,
                                                const ScanData &data, const WeirdIndex &wi,
                                                const std::vector<PairedBkCand> &cands, const TwinMap &twin,
                                                int64_t n_node33, BarcodeNamer &bcd_names) {
    double sr = std::max(gd.gap_distance990, 10000.0);
    std::vector<std::pair<double, double>> regR, regL;
    std::vector<const PairedBkCand *> kept;
    for (const auto &c : cands) {
        int t1 = genome.name2tid.at(c.chrm1), t2 = genome.name2tid.at(c.chrm2);
        if (genome.alt_tids.count(t1) || genome.alt_tids.count(t2)) continue;
        kept.push_back(&c);
        const std::pair<int, std::pair<int64_t, const std::string *>> sides[2] = {{t1, {c.start1, &c.endtype1}},
                                                                                  {t2, {c.start2, &c.endtype2}}};
        for (const auto &sd : sides) {
            bool R = *sd.second.second == "R_end";
            double s = R ? (double)sd.second.first - 2 * sr : (double)sd.second.first - sr;
            double ks = (double)((int64_t)sd.first * FIX_LENGTH) + s;
            (R ? regR : regL).emplace_back(ks, ks + 3 * sr);
        }
    }
    auto mR = merge_regions(regR), mL = merge_regions(regL);
    const int64_t min_len = 2000;
    std::vector<int64_t> sel;
    for (int64_t i = 0; i < data.frags.size(); ++i) {
        const FragRec &f = data.frags[i];
        if ((int64_t)f.end - f.start < min_len) continue;
        int64_t ks = (int64_t)f.tid * FIX_LENGTH + f.start, ke = (int64_t)f.tid * FIX_LENGTH + f.end;
        if (!(in_regions(ks, mL) || in_regions(ke, mR))) continue;
        if (!data.frag_excluded.empty() && data.frag_excluded[i]) continue;
        sel.push_back(i);
    }
    LOG_INFO("number of fragments in candidate regions: %zu", sel.size());
    FragmentIndex fi(data, wi, sel);
    std::vector<QuantifiedCand> out;
    for (size_t ci = 0; ci < kept.size(); ++ci) {
        PairedBkCand c = *kept[ci];
        int t1 = genome.name2tid.at(c.chrm1), t2 = genome.name2tid.at(c.chrm2);
        if ((int64_t)t1 * FIX_LENGTH + c.start1 > (int64_t)t2 * FIX_LENGTH + c.start2) {   // format_self()
            std::swap(c.chrm1, c.chrm2);
            std::swap(c.start1, c.start2);
            std::swap(c.end1, c.end2);
            std::swap(c.endtype1, c.endtype2);
            std::swap(t1, t2);
        }
        if ((ci + 1) % 1000 == 0) LOG_INFO("quantified %zu candidate calls", ci + 1);
        int64_t bk1 = c.start1, bk2 = c.start2;
        double s1, e1, s2, e2, srq = gd.gap_distance990;
        if (c.endtype1 == "L_end") { s1 = (double)(c.start1 - 100); e1 = s1 + srq + 100; }
        else { e1 = (double)(c.end1 + 100); s1 = e1 - srq - 100; }
        if (c.endtype2 == "L_end") { s2 = (double)(c.start2 - 100); e2 = s2 + srq + 100; }
        else { e2 = (double)(c.end2 + 100); s2 = e2 - srq - 100; }
        std::vector<FragView> l1 = fi.region(t1, s1, e1, c.endtype1), l2 = fi.region(t2, s2, e2, c.endtype2);
        std::vector<FragView> sh1, sh2, same, sp1, sp2;
        shared_fragments(l1, l2, sh1, sh2, same);
        split_same_fragments(data, wi, gd, same, sp1, sp2);
        if ((int64_t)(sh1.size() + sp1.size()) < cfg.min_support_fragments()) continue;
        sh1.insert(sh1.end(), sp1.begin(), sp1.end());
        sh2.insert(sh2.end(), sp2.begin(), sp2.end());
        int64_t n_pe = 0;
        for (size_t k = 0; k < sh1.size(); ++k)
            if (exist_read_pair_support(wi, sh1[k], sh2[k], c.endtype1, c.endtype2)) ++n_pe;
        std::string ids1, ids2, bcds;
        for (const auto &v : sh1) ids1 += std::to_string(v.frag_id) + ",";
        for (const auto &v : sh2) ids2 += std::to_string(v.frag_id) + ",";
        for (const auto &v : sh1) bcds += bcd_names(v.bcd) + ",";
        // _logp_nosv_one_mol
        std::vector<int64_t> frm_len, gap_on;
        for (size_t k = 0; k < sh1.size(); ++k) {
            const FragView &a = sh1[k], &b = sh2[k];
            int64_t gap;
            if (a.tid != b.tid) gap = FIX_LENGTH;
            else gap = std::max(a.start, b.start) - std::min(a.end, b.end);
            if (gap > 0) gap_on.push_back(gap);
            frm_len.push_back(a.length() + b.length() + gap);
        }
        double lf = cal_logp_fragment_length(gd, frm_len);
        double lon = cal_logp_gap_distance(gd, gap_on, gd.read_per_bp_genome), loff = 0.0;
        double gon = -lon, goff = -loff, lfl = -lf;
        // _logp_nosv_two_mol
        double area_fold = std::pow((double)gd.genome_length / gd.gap_distance_cutoff, 2.0);
        double lmda = (double)n_node33 / area_fold;
        double logpmf = poisson_logpmf((double)sh1.size(), lmda) / LOG10;
        double lbc = -(logpmf + std::log10(area_fold));
        double d1 = dbo_score(twin, t1, bk1, cfg.dbo_bin_size), d2 = dbo_score(twin, t2, bk2, cfg.dbo_bin_size);
        double llr = std::min(std::max(gon, lfl) / 1.5, lbc) + 3 * n_pe + d1 + d2;
        // _svtype
        std::vector<int64_t> st1, en1, st2, en2;
        for (const auto &f : sh1) { st1.push_back(f.start); en1.push_back(f.end); }
        for (const auto &f : sh2) { st2.push_back(f.start); en2.push_back(f.end); }
        double s1l = estimate_breakpoint_logp(gd, st1), e1l_ = estimate_breakpoint_logp(gd, en1);
        double s2l = estimate_breakpoint_logp(gd, st2), e2l_ = estimate_breakpoint_logp(gd, en2);
        double et1 = c.endtype1 == "L_end" ? s1l - e1l_ : e1l_ - s1l;
        double et2 = c.endtype2 == "L_end" ? s2l - e2l_ : e2l_ - s2l;
        std::string sv;
        if (c.endtype1 == c.endtype2) sv = "INV";
        else if (c.endtype1 == "L_end" && c.endtype2 == "R_end") sv = median_of(st1) > median_of(en2) ? "DEL" : "DUP";
        else if (c.endtype1 == "R_end" && c.endtype2 == "L_end") sv = median_of(en1) > median_of(st2) ? "DUP" : "DEL";
        else sv = "UNK";
        if (c.chrm1 != c.chrm2) sv = "TRA";
        int tid1 = sh1[0].tid, tid2 = sh2[0].tid;
        auto r6 = [](double x) { return py_round_value(x, 6); };   // values were exchanged as '%f' text
        QuantifiedCand q;
        q.chrm1 = genome.names[tid1];
        q.start1 = bk1;
        q.end1 = bk1 + 1;
        q.chrm2 = genome.names[tid2];
        q.start2 = bk2;
        q.end2 = bk2 + 1;
        q.svtype = sv;
        q.svlength = tid1 == tid2 ? std::to_string(std::llabs(bk1 - bk2)) : "N.A.";
        q.num_fragment_support = (int64_t)sh1.size();
        q.endtype1 = c.endtype1;
        q.endtype2 = c.endtype2;
        q.score = r6(llr);
        q.logp_nosv_one_mol = r6(gon);
        q.logp_nosv_two_mol = r6(goff);
        q.logp_sv_one_mol = r6(lfl);
        q.logp_sv_two_mol = r6(lbc);
        q.dbo_score1 = r6(d1);
        q.dbo_score2 = r6(d2);
        q.type_score = r6(std::min(et1, et2));
        q.endtype1_logp = r6(et1);
        q.endtype2_logp = r6(et2);
        q.start1_logp = r6(s1l);
        q.end1_logp = r6(e1l_);
        q.start2_logp = r6(s2l);
        q.end2_logp = r6(e2l_);
        q.support_frm_ids1 = ids1;
        q.support_frm_ids2 = ids2;
        q.support_barcodes = bcds;
        q.tid1 = tid1;
        q.tid2 = tid2;
        q.n_readpair_support = n_pe;
        out.push_back(std::move(q));
    }
    return out;
}

std::vector<QuantifiedCand> merge_quantified(const std::vector<QuantifiedCand> &calls, double min_score) {
    int64_t n = (int64_t)calls.size();
    std::vector<QuantifiedCand> merged;
    if (n == 0) return merged;
    std::vector<std::set<int64_t>> sets(n);
    std::unordered_map<int64_t, std::vector<int64_t>> inv;
    std::vector<int64_t> fid_order;
    for (int64_t i = 0; i < n; ++i) {
        sets[i] = calls[i].all_frm_ids();
        for (int64_t fid : sets[i]) inv[fid].push_back(i);
    }
    std::map<std::pair<int64_t, int64_t>, int64_t> shared;
    for (const auto &kv : inv) {
        const auto &lst = kv.second;
        for (size_t a = 0; a < lst.size(); ++a)
            for (size_t b = a + 1; b < lst.size(); ++b) shared[{lst[a], lst[b]}]++;
    }
    std::vector<int64_t> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    std::function<int64_t(int64_t)> find = [&](int64_t x) { return parent[x] == x ? x : parent[x] = find(parent[x]); };
    for (const auto &kv : shared) {
        int64_t i = kv.first.first, j = kv.first.second;
        if (kv.second >= (int64_t)std::min(sets[i].size(), sets[j].size()) / 2) {   // Python 2 integer division
            int64_t a = find(i), b = find(j);
            if (a != b) parent[std::max(a, b)] = std::min(a, b);
        }
    }
    std::unordered_map<int64_t, int64_t> label;
    std::vector<std::vector<int64_t>> groups;
    for (int64_t i = 0; i < n; ++i) {
        int64_t r = find(i);
        auto it = label.find(r);
        if (it == label.end()) { it = label.emplace(r, (int64_t)groups.size()).first; groups.emplace_back(); }
        groups[it->second].push_back(i);
    }
    for (const auto &grp : groups) {
        int64_t best = grp[0];
        double bs = calls[best].score * 1e4 + calls[best].type_score;
        for (size_t k = 1; k < grp.size(); ++k) {
            double s = calls[grp[k]].score * 1e4 + calls[grp[k]].type_score;
            if (s > bs) { best = grp[k]; bs = s; }
        }
        if (!(calls[best].score < min_score)) merged.push_back(calls[best]);
    }
    return merged;
}

}  // namespace lsv
