// Numerical helpers that reproduce numpy's results bit for bit (numpy 2.x, float64), so that LinkedSV 2.0 writes
// exactly what LinkedSV 1.4 wrote: pairwise summation (np.sum / np.mean of float arrays), np.percentile with the
// default 'linear' method, np.median.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace lsv {
namespace np {

// numpy's pairwise summation of a contiguous float64 array (umath loops: blocks of 8, PW_BLOCKSIZE 128)
inline double pairwise_sum(const double *a, int64_t n) {
    if (n < 8) {
        double res = 0.;
        for (int64_t i = 0; i < n; ++i) res += a[i];
        return res;
    }
    if (n <= 128) {
        double r[8];
        for (int j = 0; j < 8; ++j) r[j] = a[j];
        int64_t i = 8;
        for (; i < n - (n % 8); i += 8)
            for (int j = 0; j < 8; ++j) r[j] += a[i + j];
        double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for (; i < n; ++i) res += a[i];
        return res;
    }
    int64_t n2 = n / 2;
    n2 -= n2 % 8;
    return pairwise_sum(a, n2) + pairwise_sum(a + n2, n - n2);
}

// np.sum of a contiguous float64 array, and row sums of a C-contiguous 2-D array (axis=1): pairwise summation of
// all elements (checked against numpy 2.5 on random data)
inline double sum(const double *a, int64_t n) { return pairwise_sum(a, n); }
inline double sum(const std::vector<double> &v) { return pairwise_sum(v.data(), (int64_t)v.size()); }

inline double mean(const std::vector<double> &v) { return sum(v) / (double)v.size(); }

// numpy _lerp
inline double lerp(double a, double b, double t) {
    double d = b - a;
    return t >= 0.5 ? b - d * (1 - t) : a + d * t;
}

// np.percentile(values, q) with method='linear' on an already sorted array (q in percent)
inline double percentile_sorted(const std::vector<double> &s, double q) {
    int64_t n = (int64_t)s.size();
    double qq = q / 100.0;
    double vi = (double)(n - 1) * qq;
    if (vi >= (double)(n - 1)) return s[n - 1];
    if (vi < 0) return s[0];
    double prev = std::floor(vi);
    int64_t pi = (int64_t)prev;
    return lerp(s[pi], s[pi + 1], vi - prev);
}

// np.median of an already sorted array (mean of the two middle values for even n)
inline double median_sorted(const std::vector<double> &s) {
    size_t n = s.size();
    if (n % 2) return s[n / 2];
    return (s[n / 2 - 1] + s[n / 2]) / 2.0;
}

template <class T>
std::vector<double> sorted_as_double(const std::vector<T> &v) {
    std::vector<double> d(v.begin(), v.end());
    std::sort(d.begin(), d.end());
    return d;
}

}  // namespace np
}  // namespace lsv
