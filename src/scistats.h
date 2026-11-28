// Statistical functions with the exact results of scipy.special / scipy.stats (Cephes code, as used by scipy),
// so that LinkedSV 2.0 reproduces LinkedSV 1.4's scores bit for bit.
#pragma once
#include <cmath>


namespace lsv {
namespace cephes {

const double MAXLOG = 7.09782712893383996843E2;
const double SQRTH = 7.07106781186547524401E-1;

inline double polevl(double x, const double coef[], int N) {
    const double *p = coef;
    double ans = *p++;
    int i = N;
    do ans = ans * x + *p++;
    while (--i);
    return ans;
}

inline double p1evl(double x, const double coef[], int N) {
    const double *p = coef;
    double ans = x + *p++;
    int i = N - 1;
    do ans = ans * x + *p++;
    while (--i);
    return ans;
}

double erf(double x);

inline double erfc(double a) {
    static const double P[] = {2.46196981473530512524E-10, 5.64189564831068821977E-1, 7.46321056442269912687E0,
                               4.86371970985681366614E1,   1.96520832956077098242E2,  5.26445194995477358631E2,
                               9.34528527171957607540E2,   1.02755188689515710272E3,  5.57535335369399327526E2};
    static const double Q[] = {1.32281951154744992508E1, 8.67072140885989742329E1, 3.54937778887819891062E2,
                               9.75708501743205489753E2, 1.82390916687909736289E3, 2.24633760818710981792E3,
                               1.65666309194161350182E3, 5.57535340817727675546E2};
    static const double R[] = {5.64189583547755073984E-1, 1.27536670759978104416E0, 5.01905042251180477414E0,
                               6.16021097993053585195E0,  7.40974269950448939160E0, 2.97886665372100240670E0};
    static const double S[] = {2.26052863220117276590E0, 9.39603524938001434673E0, 1.20489539808096656605E1,
                               1.70814450747565897222E1, 9.60896809063285878198E0, 3.36907645100081516050E0};
    if (std::isnan(a)) return NAN;
    double x = a < 0.0 ? -a : a;
    if (x < 1.0) return 1.0 - cephes::erf(a);
    double z = -a * a;
    if (z < -MAXLOG) return a < 0 ? 2.0 : 0.0;
    z = std::exp(z);
    double p, q;
    if (x < 8.0) {
        p = polevl(x, P, 8);
        q = p1evl(x, Q, 8);
    } else {
        p = polevl(x, R, 5);
        q = p1evl(x, S, 6);
    }
    double y = (z * p) / q;
    if (a < 0) y = 2.0 - y;
    if (y != 0.0) return y;
    return a < 0 ? 2.0 : 0.0;
}

inline double erf(double x) {
    static const double T[] = {9.60497373987051638749E0, 9.00260197203842689217E1, 2.23200534594684319226E3,
                               7.00332514112805075473E3, 5.55923013010394962768E4};
    static const double U[] = {3.35617141647503099647E1, 5.21357949780152679795E2, 4.59432382970980127987E3,
                               2.26290000613890934246E4, 4.92673942608635921086E4};
    if (std::isnan(x)) return NAN;
    if (x < 0.0) return -cephes::erf(-x);
    if (std::fabs(x) > 1.0) return 1.0 - cephes::erfc(x);
    double z = x * x;
    return x * polevl(z, T, 4) / p1evl(z, U, 5);
}

// standard normal CDF (scipy.special.ndtr)
inline double ndtr(double a) {
    if (std::isnan(a)) return NAN;
    double x = a * SQRTH;
    double z = std::fabs(x);
    double y;
    if (z < SQRTH) {
        y = 0.5 + 0.5 * cephes::erf(x);
    } else {
        y = 0.5 * cephes::erfc(z);
        if (x > 0) y = 1.0 - y;
    }
    return y;
}

}  // namespace cephes

// scipy.stats.norm.sf(z) = ndtr(-z)
inline double norm_sf(double z) { return cephes::ndtr(-z); }

// scipy.stats.gamma.logsf(x, a, scale=scale) (rv_continuous._logsf of scipy 1.18): above the median
// (gammaincinv(a, 0.5)) log(gammaincc(a, x)), otherwise log1p(-gammainc(a, x)); 0 for x <= 0  (scistats.cpp)
double gamma_logsf(double x, double a, double scale);
// scipy.special.gammaln
double gammaln(double x);
// scipy.stats.poisson.logpmf(k, mu) = xlogy(k, mu) - gammaln(k + 1) - mu
double poisson_logpmf(double k, double mu);

}  // namespace lsv
