#include "dbo.h"

#include <algorithm>
#include <cmath>

#include "scistats.h"
#include "util.h"

namespace lsv {

namespace {

inline int64_t floordiv(int64_t a, int64_t b) {
    int64_t q = a / b;
    return (a % b != 0 && ((a < 0) != (b < 0))) ? q - 1 : q;
}

// cal_centroid_from_depth_list() for windows [starts, starts + win), as dbo._centroids
std::vector<double> centroids(const std::vector<int64_t> &depth_int, int64_t start_offset, int64_t n_win, int64_t step,
                              int64_t win, int bin_size) {
    int64_t n = (int64_t)depth_int.size();
    std::vector<double> cd(n + 1), cw(n + 1);
    cd[0] = cw[0] = 0.0;
    double sd = 0, sw = 0;
    for (int64_t i = 0; i < n; ++i) {
        double d = (double)depth_int[i];
        sd += d;
        sw += (double)i * (double)bin_size * d;
        cd[i + 1] = sd;
        cw[i + 1] = sw;
    }
    std::vector<double> c(n_win);
    for (int64_t k = 0; k < n_win; ++k) {
        int64_t starts = k * step + start_offset;
        int64_t s = floordiv(starts, bin_size), e = floordiv(starts + win, bin_size);
        bool invalid = starts < 0 || e >= n || s >= n;
        int64_t sc = std::min(std::max<int64_t>(s, 0), n), ec = std::min(std::max<int64_t>(e, 0), n);
        double tot = cd[ec] - cd[sc], num = cw[ec] - cw[sc];
        double v = (tot == 0 || invalid) ? -1.0 : num / tot;
        c[k] = np_round(v, 2);   // values were exchanged as %.2f text in the original
    }
    return c;
}

}  // namespace

std::map<int, DepthTable> read_depth_tables(const ScanData &data, int bin_size) {
    std::map<int, DepthTable> out;
    for (const auto &kv : data.bins) {
        const ContigBins &b = kv.second;
        DepthTable &t = out[kv.first];
        int64_t n = b.depth_high.size();
        t.hi.resize(n);
        t.tot.resize(n);
        for (int64_t i = 0; i < n; ++i) {
            t.hi[i] = (double)b.depth_high[i] / bin_size;
            t.tot[i] = t.hi[i] + (double)b.depth_low[i] / bin_size;
        }
    }
    return out;
}

TwinMap build_twin_windows(const Config &cfg, const ScanData &data) {
    int64_t win = cfg.twin_win_size() - cfg.twin_win_size() % cfg.dbo_bin_size;
    TwinMap out;
    for (const auto &kv : data.bins) {
        const ContigBins &b = kv.second;
        TwinWindows &w = out[kv.first];
        w.n = b.twin_w1.size();
        w.m1 = b.twin_w1.data();
        w.m2 = b.twin_w2.data();
        w.m0 = b.twin_ov.data();
        std::vector<int64_t> depth_int(b.depth_high.size());
        for (int64_t i = 0; i < b.depth_high.size(); ++i)
            depth_int[i] = floordiv(b.depth_high[i], cfg.depth_bin);   // (int) of the %.2f high-quality depth
        w.c1 = centroids(depth_int, -win, w.n, cfg.dbo_bin_size, win, cfg.depth_bin);
        w.c2 = centroids(depth_int, 0, w.n, cfg.dbo_bin_size, win, cfg.depth_bin);
    }
    return out;
}

std::vector<std::pair<std::string, std::string>> compute_dbo_scores(const Config &cfg, TwinMap &tw) {
    const double c = 1.05;
    std::vector<DboContig> contigs;
    for (auto &kv : tw) {
        TwinWindows &w = kv.second;
        contigs.push_back(DboContig{w.m1, w.m2, w.m0, w.c1.data(), w.c2.data(), w.n});
    }
    DboModel m;
    try {
        dbo_fit(contigs, cfg.is_wgs, c, m);
    } catch (const std::runtime_error &e) {
        throw InputError(e.what());
    }
    LOG_INFO("DBO model: a=%.4f b=%.4f alpha=%.6f logn=%.4f (%lld windows); Y mean=%.4f sd_r=%.4f", m.a, m.b, m.alpha,
             m.logn, (long long)m.n_fit, m.y_mean, m.y_std_r);
    const std::vector<double> &y_pct = m.y_pct, &bk = m.bk_list;
    for (auto &kv : tw) {
        TwinWindows &w = kv.second;
        w.predicted.resize(w.n);
        w.emp_logp.resize(w.n);
        w.logp.resize(w.n);
        for (int64_t i = 0; i < w.n; ++i) {
            double m1 = w.m1[i], m2 = w.m2[i], m0 = w.m0[i];
            bool ok = !(m1 < m.min_m1 || m2 < m.min_m2 || w.c1[i] < 0 || w.c2[i] < 0 || m1 > m.max_m1 || m2 > m.max_m2);
            double pm0 = std::exp(m.a * std::log(ok ? m1 : 1.0) + m.b * std::log(ok ? m2 : 1.0) +
                                  m.alpha * (w.c2[i] - w.c1[i]) - m.logn);
            double pn = std::floor(pm0 + 0.5);
            pn = std::min(pn, std::min(m1, m2));
            double m0a = m0 < 1 ? m0 + 0.2 : m0;
            double Yw = std::log2((pn + 1e-3) / m0a);
            double emp_p;
            if (!y_pct.empty()) {
                int64_t idx = (int64_t)(std::upper_bound(y_pct.begin(), y_pct.end(), Yw) - y_pct.begin()) - 1;
                idx = std::min<int64_t>(std::max<int64_t>(idx, 0), (int64_t)y_pct.size() - 1);
                emp_p = (100.0 - bk[idx]) / 100.0;
            } else {
                emp_p = 1.0;
            }
            double z = m.y_std_r > 0 ? (Yw - m.y_mean) / m.y_std_r : 0.0;
            double p = norm_sf(z);
            double logp = p < 1e-100 ? 100.0 : -std::log10(std::max(p, 1e-300));
            w.predicted[i] = ok ? (int32_t)pn : -1;
            w.emp_logp[i] = (float)np_round(ok ? -std::log10(emp_p) : 0.0, 4);
            w.logp[i] = np_round(ok ? logp : 0.0, 4);   // %.4f text round-trip of the original
        }
    }
    auto F = json_float;
    return {{"a", F(m.a)}, {"b", F(m.b)}, {"alpha", F(m.alpha)}, {"logn", F(m.logn)}, {"min_m1", F(m.min_m1)},
            {"min_m2", F(m.min_m2)}, {"max_m1", F(m.max_m1)}, {"max_m2", F(m.max_m2)}, {"Y_mean", F(m.y_mean)},
            {"Y_std_r", F(m.y_std_r)}, {"Y_std_l", F(m.y_std_l)}, {"n_windows_fit", std::to_string(m.n_fit)}};
}

void write_bcd13(const std::string &path, const TwinMap &tw, int win, int bin_size) {
    OutFile f(path);
    f.write("#tid\twin2_start_pos\twin2_end_pos\tn_bcd_win1\tn_bcd_win2\tn_ovl_bcd\tpredicted_n_ovl_bcd\t"
            "minus_log10_empirical_p_value\tminus_log10_p_value\n");
    std::string buf;
    for (const auto &kv : tw) {
        const TwinWindows &w = kv.second;
        for (int64_t i = 0; i < w.n; ++i) {
            buf += fmt("%d\t%lld\t%lld\t%d\t%d\t%d\t%d\t%.4f\t%.4f\n", kv.first, (long long)(i * bin_size),
                       (long long)(i * bin_size + win), w.m1[i], w.m2[i], w.m0[i], w.predicted[i],
                       (double)w.emp_logp[i], w.logp[i]);
            if (buf.size() > (1 << 20)) { f.write(buf); buf.clear(); }
        }
    }
    f.write(buf);
    f.close();
}

double dbo_score(const TwinMap &tw, int tid, int64_t pos, int bin_size) {
    auto it = tw.find(tid);
    if (it == tw.end()) return 0.0;
    int64_t i = (int64_t)((double)pos / bin_size);
    if (0 <= i && i < (int64_t)it->second.logp.size()) return it->second.logp[i];
    return 0.0;
}

}  // namespace lsv
