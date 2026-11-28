// Port of LinkedSV cnv.cpp / cnv_detection.cpp / small_deletion_detection.cpp.
// Algorithms are kept as in the original; changes:
//   * input from memory instead of text files, output as a string
//   * exit(1) replaced with exceptions
//   * out-of-bounds accesses of the original fixed (documented inline)
#include "cnv_api.h"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <atomic>
#include <cstdint>
#include <exception>
#include <condition_variable>
#include <mutex>
#include <numeric>
#include <thread>

namespace lsv {
namespace {

const int MAX_DEPTH = 10000 * 100;
const int MAX_FRM_DEPTH = 10000;
const int min_pass_score = 20;

struct QuantileNumbers {
    static constexpr double invalid_value = std::numeric_limits<double>::lowest();
    std::vector<double> q, b;
    QuantileNumbers() : q(1001, invalid_value), b(1001)
    {
        for (int i = 0; i < 1001; ++i) b[i] = (double)i / 1000.0;
    }
};

void distribution_from_counts(const std::vector<int> &cnt, QuantileNumbers &qn)
{
    double total = 0;
    for (int c : cnt) total += c;
    // Same result as the original O(n * 1001) double loop: the cumulative fraction is
    // non-decreasing, so each quantile level is assigned at the first index reaching it.
    double acc = 0;
    int j = 0;
    for (size_t i = 0; i < cnt.size() && j < 1001; ++i) {
        acc += cnt[i];
        double frac = acc / total;
        while (j < 1001 && frac >= qn.b[j]) qn.q[j++] = (double)i;
    }
}

struct CNVInterval {
    int32_t tid = -1, start_pos = -1, end_pos = -1;
    float depth[4] = {0, 0, 0, 0};
    float high_qual_depth[4] = {0, 0, 0, 0};
    int32_t frm_depth[4] = {0, 0, 0, 0};
};

struct CNVCall : CNVInterval {
    float score[4] = {0, 0, 0, 0};
    int8_t cnv_hap_type = -1;
    int8_t cnv_type = 0;
    int16_t num_pe_supp[4] = {0, 0, 0, 0};
    int32_t num_cnv_bin[4] = {0, 0, 0, 0};
    float frm_depth_f[4] = {0, 0, 0, 0};
    std::string aux_info;
    std::string sv_id = ".";
};

typedef std::vector<std::vector<CNVInterval>> WG;

void fmt(std::string &out, const char *f, ...) __attribute__((format(printf, 2, 3)));
void fmt(std::string &out, const char *f, ...)
{
    char buf[4096];
    va_list ap;
    va_start(ap, f);
    int n = vsnprintf(buf, sizeof(buf), f, ap);
    va_end(ap);
    if (n < 0) return;
    if ((size_t)n < sizeof(buf)) { out.append(buf, n); return; }
    std::vector<char> big(n + 1);
    va_start(ap, f);
    vsnprintf(big.data(), big.size(), f, ap);
    va_end(ap);
    out.append(big.data(), n);
}

void build_intervals(const CnvInput &in, WG &wg)
{
    size_t n_chr = in.names.size();
    wg.assign(n_chr, {});
    for (size_t t = 0; t < n_chr; ++t) {
        int64_t lo = in.offsets[t], hi = in.offsets[t + 1];
        wg[t].resize(hi - lo);
        for (int64_t i = lo; i < hi; ++i) {
            CNVInterval &itv = wg[t][i - lo];
            const float *d = &in.depth[i * 8];
            itv.tid = (int32_t)t;
            itv.start_pos = (int32_t)((i - lo) * in.bin_size);
            itv.end_pos = itv.start_pos + in.bin_size;
            // columns: all_hi, all_tot, h1_hi, h1_tot, h2_hi, h2_tot, h0_hi, h0_tot
            itv.depth[0] = d[7]; itv.depth[1] = d[3]; itv.depth[2] = d[5]; itv.depth[3] = d[1];
            itv.high_qual_depth[0] = d[6]; itv.high_qual_depth[1] = d[2];
            itv.high_qual_depth[2] = d[4]; itv.high_qual_depth[3] = d[0];
        }
    }
}

void depth_distributions(const WG &wg, std::vector<QuantileNumbers> &dq, std::vector<QuantileNumbers> &hq)
{
    dq.assign(4, QuantileNumbers());
    hq.assign(4, QuantileNumbers());
    for (int h = 0; h < 4; ++h) {
        std::vector<int> c1(MAX_DEPTH + 1, 0), c2(MAX_DEPTH + 1, 0);
        for (auto &chr : wg)
            for (auto &itv : chr) {
                if (itv.depth[3] < 0.001) continue;
                int d = (int)(itv.depth[h] * 100);
                if (d > MAX_DEPTH) d = MAX_DEPTH;
                if (d >= 0) c1[d]++;
                d = (int)(itv.high_qual_depth[h] * 100);
                if (d > MAX_DEPTH) d = MAX_DEPTH;
                if (d >= 0) c2[d]++;
            }
        distribution_from_counts(c1, dq[h]);
        distribution_from_counts(c2, hq[h]);
        for (int i = 0; i < 1001; ++i) { dq[h].q[i] /= 100.0; hq[h].q[i] /= 100.0; }
    }
}

// ----------------------------------------------------------------- CNV
struct Merged {
    int32_t tid, start_idx, end_idx, prev_idx, next_idx;
    double mean_depth = 0, variance = 0;
    int genotype = 0;
    double gt_score = 0, distance_to_next = 1e30;
    bool is_active = true;
    int8_t cnv_type = 0;
    bool pass = false;                 // filter: PASS / LOW_QUAL

    void calc_mean(const std::vector<std::vector<double>> &w)
    {
        mean_depth = 0;
        for (int32_t i = start_idx; i < end_idx; ++i) mean_depth += w[tid][i];
        mean_depth /= (end_idx - start_idx);
    }
    // O(1) mean from prefix sums (ps[i] = sum of the first i bins).  The original recomputed the
    // sum over the whole segment after every merge (quadratic in segment length).
    void calc_mean_ps(const std::vector<double> &ps)
    {
        mean_depth = (ps[end_idx] - ps[start_idx]) / (end_idx - start_idx);
    }
    void calc_var(const std::vector<std::vector<double>> &w)
    {
        variance = 0;
        for (int32_t i = start_idx; i < end_idx; ++i) { double e = w[tid][i] - mean_depth; variance += e * e; }
        variance /= (end_idx - start_idx);
    }
    void calc_genotype(double wg_mean, double wg_sd, int ccn)
    {
        double prior[5] = {1e-4, 1e-2, 0.98, 1e-2, 1e-4};
        if (ccn == 1) { double p[5] = {1e-2, 0.98, 1e-2, 1e-4, 1e-5}; std::memcpy(prior, p, sizeof p); }
        else if (ccn == 0) { double p[5] = {0.98, 1e-2, 1e-4, 1e-5, 1e-6}; std::memcpy(prior, p, sizeof p); }
        int n = end_idx - start_idx;
        double z_norm = (mean_depth - wg_mean) * std::sqrt((double)n) / wg_sd;
        double llr[5];
        for (int i = 0; i < 5; ++i) {
            double d = i * wg_mean / 2;
            double z = (mean_depth - d) * std::sqrt((double)n) / wg_sd;
            llr[i] = (z_norm * z_norm - z * z) / 2.0 + std::log(prior[i]) * std::log((double)n) * 2;
            llr[i] /= std::log(10.0);
        }
        genotype = 0;
        double mx = llr[0];
        for (int i = 1; i < 5; ++i) if (llr[i] > mx) { mx = llr[i]; genotype = i; }
        gt_score = llr[genotype];
        cnv_type = (int8_t)(genotype - ccn);
    }
};

double distance_to_next(double sd, std::vector<Merged> &v, int32_t idx)
{
    int32_t nx = v[idx].next_idx;
    double n1 = v[idx].end_idx - v[idx].start_idx;
    double n2 = v[nx].end_idx - v[nx].start_idx;
    double z = (v[idx].mean_depth - v[nx].mean_depth) / sd * std::sqrt(n1 * n2) / std::sqrt(n1 + n2);
    return z < 0 ? -z : z;
}

void merge_two(double sd, const std::vector<double> &ps, std::vector<Merged> &v, int32_t idx)
{
    if (idx < 0 || idx >= (int32_t)v.size() - 1) return;
    int32_t nx = v[idx].next_idx;
    if (nx < 0 || nx >= (int32_t)v.size()) return;
    if (!v[nx].is_active || !v[idx].is_active) throw std::runtime_error("CNV merge on inactive interval");
    v[nx].is_active = false;
    v[idx].end_idx = v[nx].end_idx;
    v[idx].next_idx = v[nx].next_idx;
    // original wrote v[size].prev_idx when merging the last element (out of bounds)
    if (v[idx].next_idx < (int32_t)v.size()) v[v[idx].next_idx].prev_idx = idx;
    v[idx].calc_mean_ps(ps);   // (the variance of the original was computed here but never used)
    if (v[idx].next_idx >= (int32_t)v.size()) v[idx].distance_to_next = 1e30;
    else v[idx].distance_to_next = distance_to_next(sd, v, idx);
}

int special_chrom(const std::string &c)
{   // -1: normal, 0: blacklist, 1: chrY, 2: chrX, 3: chrM
    int r = -1;
    if (c == "chrX" || c == "X" || c == "chrx" || c == "x") r = 2;
    if (c == "chrY" || c == "Y" || c == "chry" || c == "y") r = 1;
    if (c == "chrM" || c == "chrm" || c == "MT" || c == "M") r = 3;
    if (c == "hs37d5" || c == "hs38d1") r = 0;
    if (c.find("chrUn_") != std::string::npos || c.find("_random") != std::string::npos ||
        c.find("chrEBV") != std::string::npos) r = 0;
    if (c.find("GL000") != std::string::npos || c.find("NC_007605") != std::string::npos) r = 0;
    return r;
}

void detect_large_cnv_1chr(const CnvInput &in, double wg_mean, double wg_sd, double alpha, double min_llr,
                           int32_t min_size, const std::vector<std::vector<double>> &w, size_t tid,
                           std::vector<Merged> &v)
{
    int ccn = 2;
    int sp = special_chrom(in.names[tid]);
    v.clear();
    if (w[tid].empty()) return;
    if (sp >= 0) {
        if (sp == 0 || sp == 3) return;
        Merged whole;
        whole.tid = (int32_t)tid; whole.start_idx = 0; whole.end_idx = (int32_t)w[tid].size();
        whole.calc_mean(w);
        double gap_depth = 0; int32_t gap_bins = 0;
        for (size_t g = 0; g + 2 < in.gaps.size(); g += 3) {
            if (in.gaps[g] != (int32_t)tid) continue;
            int32_t s = in.gaps[g + 1] / in.bin_size, e = in.gaps[g + 2] / in.bin_size;
            for (int32_t i = s; i < e && i < (int32_t)w[tid].size(); ++i) { gap_depth += w[tid][i]; gap_bins++; }
        }
        double denom = (double)(whole.end_idx - whole.start_idx - gap_bins);
        double m = denom > 0 ? (whole.mean_depth * (whole.end_idx - whole.start_idx) - gap_depth) / denom : 0.0;
        if (m >= 0.75 * wg_mean) ccn = 2;
        else if (m >= 0.25 * wg_mean) ccn = 1;
        else ccn = 0;
        if (sp == 1 && ccn > 1) ccn = 1;
        if (sp == 2 && ccn < 1) ccn = 1;
    }
    int32_t n = (int32_t)w[tid].size();
    std::vector<double> ps(n + 1, 0.0);
    for (int32_t i = 0; i < n; ++i) ps[i + 1] = ps[i] + w[tid][i];
    v.resize(n);
    for (int32_t i = 0; i < n; ++i) {
        Merged &m = v[i];
        m.tid = (int32_t)tid; m.start_idx = i; m.end_idx = i + 1; m.prev_idx = i - 1; m.next_idx = i + 1;
        m.is_active = true; m.calc_mean(w); m.variance = 0; m.distance_to_next = 1e30;
    }
    // merge adjacent bins with nearly equal depth
    int32_t idx = 0;
    while (idx < n && v[idx].next_idx < n) {
        while (true) {
            double dc = v[idx].mean_depth - v[v[idx].next_idx].mean_depth;
            if (dc > 0.5 || dc < -0.5) break;
            int32_t nx = v[idx].next_idx;
            if (nx >= n || nx < 0) break;
            if (!v[nx].is_active) throw std::runtime_error("CNV: inactive interval in chain");
            v[nx].is_active = false;
            v[idx].end_idx = v[nx].end_idx;
            v[idx].next_idx = v[nx].next_idx;
            if (v[idx].next_idx < n) v[v[idx].next_idx].prev_idx = idx; // bounds fix
            if (dc != 0.0) v[idx].calc_mean_ps(ps);
            if (v[idx].next_idx >= n || v[idx].next_idx < 0) break;
        }
        idx = v[idx].next_idx;
    }
    std::multimap<double, int32_t> delta;
    for (int32_t i = 0; i + 1 < n; ++i) {
        if (!v[i].is_active) continue;
        if (v[i].next_idx >= n) continue;
        v[i].distance_to_next = distance_to_next(wg_sd, v, i);
        delta.insert({v[i].distance_to_next, i});
    }
    while (!delta.empty()) {
        auto it = delta.begin();
        if (it->first > alpha) break;
        idx = it->second;
        int32_t nx = v[idx].next_idx, pv = v[idx].prev_idx;
        if (idx >= n - 1 || nx >= n || idx < 0 || nx < 0 || !v[idx].is_active || !v[nx].is_active ||
            v[idx].distance_to_next != it->first) {
            delta.erase(it);
            continue;
        }
        merge_two(wg_sd, ps, v, idx);
        delta.erase(it);
        delta.insert({v[idx].distance_to_next, idx});
        if (pv >= 0) {
            double nd = distance_to_next(wg_sd, v, pv);
            if (nd != v[pv].distance_to_next) {
                v[pv].distance_to_next = nd;
                delta.insert({nd, pv});
            }
        }
    }
    for (auto &m : v) {
        m.pass = false;
        if (!m.is_active) continue;
        m.calc_genotype(wg_mean, wg_sd, ccn);
        if (m.cnv_type == 0) continue;
        if (m.gt_score < min_llr) continue;
        if ((m.end_idx - m.start_idx) * in.bin_size < min_size) continue;
        m.pass = true;
    }
}

// --------------------------------------------------------- small deletions
int frm_hap_type(int h0, int h1, int h2)
{
    int s = h0 + h1 + h2;
    if (h0 * 2 > s) return 0;
    if (h1 * 2 > s) return 1;
    if (h2 * 2 > s) return 2;
    return 0;
}

std::vector<std::string> split_tab(const std::string &line)
{
    std::vector<std::string> out;
    size_t s = 0;
    while (true) {
        size_t e = line.find('\t', s);
        if (e == std::string::npos) { out.push_back(line.substr(s)); break; }
        out.push_back(line.substr(s, e - s));
        s = e + 1;
    }
    if (!out.empty()) {   // strip trailing newline like split_cstring_with_delimiter
        std::string &l = out.back();
        while (!l.empty() && (l.back() == '\n' || l.back() == '\r')) l.pop_back();
    }
    return out;
}

} // namespace

std::string cnv_detection_run(const CnvInput &in, double alpha, double min_lrr, int32_t min_size, int n_threads,
                              int64_t max_bins)
{
    WG wg;
    build_intervals(in, wg);
    std::vector<QuantileNumbers> dq, hq;
    depth_distributions(wg, dq, hq);
    double wg_mean = dq[3].q[500];
    double wg_sd = wg_mean;
    std::string out;
    if (!(wg_mean > 0)) return out;  // no coverage: nothing to call
    double max_depth = wg_mean * 5;
    std::vector<std::vector<double>> w(wg.size());
    for (size_t t = 0; t < wg.size(); ++t) {
        w[t].resize(wg[t].size());
        for (size_t i = 0; i < wg[t].size(); ++i) w[t][i] = std::min<double>(wg[t][i].depth[3], max_depth);
    }
    for (size_t g = 0; g + 2 < in.gaps.size(); g += 3) {
        int32_t tid = in.gaps[g];
        if (tid < 0 || tid >= (int32_t)w.size()) continue;
        for (int32_t i = in.gaps[g + 1] / in.bin_size; i < in.gaps[g + 2] / in.bin_size; ++i) {
            if (i < 0 || i >= (int32_t)w[tid].size()) continue;
            w[tid][i] = wg_mean;
        }
    }
    // Contigs are independent: segment them on up to n_threads threads, largest first, while the bins in
    // flight stay within max_bins (a contig larger than that runs alone); output in contig order.
    std::vector<std::string> per(w.size());
    auto one = [&](size_t t) {
        std::vector<Merged> v;
        detect_large_cnv_1chr(in, wg_mean, wg_sd, alpha, min_lrr, min_size, w, t, v);
        std::string &o = per[t];
        for (auto &m : v) {
            if (!m.is_active || !m.pass) continue;
            int pos1 = m.start_idx * in.bin_size, pos2 = m.end_idx * in.bin_size;
            const char *svt = m.cnv_type < 0 ? "DEL" : (m.cnv_type > 0 ? "DUP" : "CNV_NEUTRAL");
            const char *c = in.names[t].c_str();
            fmt(o, "%s\t%d\t%d\t%s\t%d\t%d\t%s\t%s\t%s\t", c, pos1, pos1 + 1, c, pos2, pos2 + 1, svt, ".", "PASS");
            fmt(o, "%d\t%.f\t%s\tSVMETHOD=READ_DEPTH;DEPTH=%.2f;COPY_NUMBER=%d\n", (m.end_idx - m.start_idx) * in.bin_size,
                m.gt_score, "PASS", m.mean_depth, m.genotype);
        }
    };
    std::vector<size_t> order(w.size());
    std::iota(order.begin(), order.end(), (size_t)0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return w[a].size() > w[b].size(); });
    int nt = std::max(1, std::min<int>(n_threads, (int)w.size()));
    if (nt <= 1) {
        for (size_t t : order) one(t);
    } else {
        std::mutex mu;
        std::condition_variable cv;
        size_t next = 0;
        int64_t inflight = 0;
        std::exception_ptr err;
        auto worker = [&]() {
            while (true) {
                size_t t;
                int64_t need;
                {
                    std::unique_lock<std::mutex> lk(mu);
                    if (next >= order.size() || err) return;
                    t = order[next];
                    need = std::min<int64_t>((int64_t)w[t].size(), max_bins > 0 ? max_bins : INT64_MAX);
                    cv.wait(lk, [&] { return err || inflight == 0 || max_bins <= 0 || inflight + need <= max_bins; });
                    if (err) return;
                    if (next >= order.size() || order[next] != t) continue;   // taken meanwhile
                    ++next;
                    inflight += need;
                }
                try { one(t); } catch (...) { std::lock_guard<std::mutex> lk(mu); if (!err) err = std::current_exception(); }
                { std::lock_guard<std::mutex> lk(mu); inflight -= need; }
                cv.notify_all();
            }
        };
        std::vector<std::thread> th;
        for (int i = 0; i < nt; ++i) th.emplace_back(worker);
        for (auto &x : th) x.join();
        if (err) std::rethrow_exception(err);
    }
    for (auto &o : per) out += o;
    return out;
}

std::string small_deletion_run(const CnvInput &in, const std::vector<CnvFrag> &frags, const std::string &clusters)
{
    WG wg;
    build_intervals(in, wg);
    std::vector<QuantileNumbers> dq, hq;
    depth_distributions(wg, dq, hq);
    // fragment depth per bin and haplotype
    const int min_frm_length = 2000, min_frm_high_qual_reads = 6;
    for (const CnvFrag &f : frags) {
        if (f.tid < 0 || f.tid >= (int32_t)wg.size()) continue;
        if (f.end - f.start < min_frm_length) continue;
        if (f.n_high < min_frm_high_qual_reads || f.n_high * 2 < f.n_reads) continue;
        int h = frm_hap_type(f.hp0, f.hp1, f.hp2);
        int32_t s = f.start / in.bin_size, e = f.end / in.bin_size;
        for (int32_t i = s; i < e && i < (int32_t)wg[f.tid].size(); ++i)
            if (wg[f.tid][i].frm_depth[h] < MAX_FRM_DEPTH) wg[f.tid][i].frm_depth[h]++;
    }
    for (auto &chr : wg)
        for (auto &itv : chr) itv.frm_depth[3] = itv.frm_depth[0] + itv.frm_depth[1] + itv.frm_depth[2];

    // depth-rate quantiles
    std::vector<QuantileNumbers> rq(4);
    for (int h = 0; h < 4; ++h) {
        std::vector<float> r;
        for (auto &chr : wg)
            for (auto &itv : chr) {
                if (itv.frm_depth[h] == 0 || itv.depth[h] < 0.001) continue;
                r.push_back(itv.depth[h] / itv.frm_depth[h]);
            }
        std::sort(r.begin(), r.end());
        for (int i = 0; i < 1001; ++i) {
            if (r.empty()) { rq[h].q[i] = 0; continue; }
            size_t idx = (size_t)((double)r.size() * rq[h].b[i] + 0.5);
            if (idx >= r.size()) idx = r.size() - 1;   // original read r[size] for b=1.0
            rq[h].q[i] = r[idx];
        }
    }
    float lower_cut[4] = {0, 0, 0, 0};
    for (int h = 1; h < 4; ++h) lower_cut[h] = (float)(dq[h].q[500] / 10.0);

    float wg_mean_frm[4] = {0, 0, 0, 0};
    for (int h = 0; h < 4; ++h) {
        double md = dq[h].q[500], mr = rq[h].q[500];
        if (!(mr > 0)) {
            // The original exit(1)s here, losing all read-pair deletions.  A haplotype class without
            // informative bins (e.g. no unphased reads) is simply never used for validation.
            wg_mean_frm[h] = std::numeric_limits<float>::infinity();
            continue;
        }
        wg_mean_frm[h] = (float)(md / mr);
    }
    if (wg.empty() || wg[0].empty()) throw std::runtime_error("empty depth profile");

    std::string out;
    std::istringstream ss(clusters);
    std::string line;
    std::map<std::string, int> name2tid;
    for (size_t t = 0; t < in.names.size(); ++t) name2tid[in.names[t]] = (int)t;
    while (std::getline(ss, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> col = split_tab(line);
        if (col.size() < 14) throw std::invalid_argument("weird read cluster lines must have 14 columns");
        CNVCall d;
        auto it = name2tid.find(col[0]);
        if (it == name2tid.end()) continue;
        d.tid = it->second;
        d.start_pos = std::stoi(col[1]);
        d.end_pos = std::stoi(col[4]);
        d.num_pe_supp[3] = (int16_t)std::stoi(col[9]);
        d.num_pe_supp[0] = (int16_t)std::stoi(col[10]);
        d.num_pe_supp[1] = (int16_t)std::stoi(col[11]);
        d.num_pe_supp[2] = (int16_t)std::stoi(col[12]);
        d.aux_info = col[13];
        int32_t s = d.start_pos / in.bin_size, e = d.end_pos / in.bin_size;
        int32_t n_bins_chr = (int32_t)wg[d.tid].size();
        d.cnv_type = 0;
        d.cnv_hap_type = -1;
        for (int h = 0; h < 4; ++h) {
            float dep = 0, hqd = 0, fd = 0;
            int32_t ncnv = 0;
            for (int32_t i = s; i < e; ++i) {
                if (i < 0 || i >= n_bins_chr) continue;
                const CNVInterval &itv = wg[d.tid][i];
                dep += itv.depth[h];
                fd += itv.frm_depth[h];
                hqd += itv.high_qual_depth[h];
                if (itv.depth[h] < lower_cut[h] && itv.frm_depth[h] > wg_mean_frm[h] / 4.0) ncnv++;
            }
            float bc = (float)(e - s);
            d.depth[h] = dep / bc;
            d.high_qual_depth[h] = hqd / bc;
            d.frm_depth_f[h] = fd / bc;
            d.num_cnv_bin[h] = ncnv;
            if ((double)ncnv > 0.667 * (double)(e - s) && d.num_pe_supp[h] >= 2)
                d.score[h] = (float)(d.num_pe_supp[h] * 2 + ncnv);
            else
                d.score[h] = 0;
            if (d.score[h] > 20) {
                d.cnv_type = -1;
                if (d.cnv_hap_type == -1 || d.score[h] > d.score[d.cnv_hap_type]) d.cnv_hap_type = (int8_t)h;
            }
        }
        if (d.cnv_type == 0 || d.score[d.cnv_hap_type] < min_pass_score) continue;
        const char *c = in.names[d.tid].c_str();
        fmt(out, "%s\t%d\t%d\t%s\t%d\t%d\t", c, d.start_pos, d.start_pos + 1, c, d.end_pos, d.end_pos + 1);
        fmt(out, "%s\t%s\t%d\t%.f\t%s\t", "DEL", ".", d.end_pos - d.start_pos, d.score[d.cnv_hap_type], "PASS");
        if (d.cnv_hap_type > 0) {
            const char *hs = d.cnv_hap_type == 1 ? "hap1" : (d.cnv_hap_type == 2 ? "hap2" : "both");
            fmt(out, "SVMETHOD=READ_PAIR;SV_HAP_TYPE=%s;NUM_READ_PAIR=%d;DEPTH=%.2f\n", hs,
                (int)d.num_pe_supp[d.cnv_hap_type], d.depth[d.cnv_hap_type]);
        } else {
            fmt(out, "SVMETHOD=READ_PAIR;SV_HAP_TYPE=unknown\n");
        }
    }
    return out;
}

} // namespace lsv
