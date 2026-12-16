#include "zag_cd.h"
#include <math.h>

static double soft_threshold(double x, double lambda)
{
    if (x > lambda) return x - lambda;
    if (x < -lambda) return x + lambda;
    return 0;
}

/* KKT violation of coordinate j: the smooth gradient s = r_j + ridge_j b_j
 * must satisfy 0 in s + lasso_j * sign(b_j) + normal cone of [lo_j, hi_j]. */
static double kkt_violation(double s, double lambda, double b, double lo, double hi)
{
    double sub = (b > 0) ? lambda : (b < 0) ? -lambda : 0;
    if (b > lo && b < hi) {
        if (b == 0) return fmax(0, fabs(s) - lambda);
        return fabs(s + sub);
    }
    if (b >= hi) { /* normal cone [0, inf): need s + sub <= 0 */
        if (b == 0) return fmax(0, s - lambda);
        return fmax(0, s + sub);
    }
    /* b <= lo: normal cone (-inf, 0]: need s + sub >= 0 */
    if (b == 0) return fmax(0, -lambda - s);
    return fmax(0, -(s + sub));
}

double zag_cd(size_t k, const double *h, const double *g,
              const double *lasso, const double *ridge,
              const double *lo, const double *hi,
              double *beta, double *r, size_t maxit, double tol,
              size_t *sweeps, int *converged)
{
    /* r = g - H beta, maintained incrementally. */
    for (size_t j = 0; j < k; ++j) {
        double hb = 0;
        const double *col = h + k * j;
        for (size_t i = 0; i < k; ++i) hb += col[i] * beta[i];
        r[j] = g[j] - hb;
    }
    size_t it = 0;
    int done = 0;
    while (it < maxit) {
        double delta = 0;
        for (size_t j = 0; j < k; ++j) {
            const double *col = h + k * j;
            double hjj = col[j];
            double c = r[j] + hjj * beta[j]; /* g_j - sum_{i != j} H_ji beta_i */
            double denom = hjj + ridge[j];
            double b = soft_threshold(c, lasso[j]) / denom;
            if (b < lo[j]) b = lo[j];
            if (b > hi[j]) b = hi[j];
            double d = b - beta[j];
            if (d != 0) {
                for (size_t i = 0; i < k; ++i) r[i] -= d * col[i];
                beta[j] = b;
                if (fabs(d) > delta) delta = fabs(d);
            }
        }
        ++it;
        if (delta < tol) {
            done = 1;
            break;
        }
    }
    *sweeps = it;
    *converged = done;
    double kkt = 0;
    for (size_t j = 0; j < k; ++j) {
        /* Smooth gradient is H beta - g = -r, plus the ridge term. */
        double v = kkt_violation(-r[j] + ridge[j] * beta[j], lasso[j], beta[j], lo[j], hi[j]);
        if (v > kkt) kkt = v;
    }
    return kkt;
}
