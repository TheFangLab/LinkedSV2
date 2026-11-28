// The only translation unit that includes the vendored xsf (scipy.special) headers.
#include "scistats.h"

#include "xsf/cephes/gamma.h"
#include "xsf/cephes/igam.h"
#include "xsf/cephes/igami.h"

namespace lsv {

double gamma_logsf(double x, double a, double scale) {
    double xs = (x - 0.0) / scale;
    if (std::isnan(xs) || std::isnan(a)) return NAN;
    if (xs <= 0) return 0.0;
    if (std::isinf(xs)) return -INFINITY;
    double median = xsf::cephes::igami(a, 0.5);
    if (xs > median) return std::log(xsf::cephes::igamc(a, xs));
    return std::log1p(-xsf::cephes::igam(a, xs));
}

double gammaln(double x) { return xsf::cephes::lgam(x); }

double poisson_logpmf(double k, double mu) {
    double xl = (k == 0 && !std::isnan(mu)) ? 0.0 : k * std::log(mu);
    return xl - gammaln(k + 1) - mu;
}

}  // namespace lsv
