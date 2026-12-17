#include "zag_cd.h"
#include <math.h>

static double soft_threshold(double x, double lambda)
{
    if (x > lambda) return x - lambda;
    if (x < -lambda) return x + lambda;
    return 0;
}

/* The coordinate's minimiser before its bounds. With no curvature
 * (denom = H_jj + ridge_j <= 0, an all-zero column of X'WX) the objective is
 * flat in b_j, since c is then 0 too, and 0 is taken, so that the bounds
 * give the projection of 0 onto [lo_j, hi_j] (#66). A non-finite c or
 * denominator gives NaN, which ends the solve unconverged. */
static double coordinate_min(double c, double lasso, double denom)
{
    if (!isfinite(c) || !isfinite(denom)) return NAN;
    if (denom <= 0) return 0;
    return soft_threshold(c, lasso) / denom;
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

double zag_cd(const zag_hessian *h, const double *g,
              const double *lasso, const double *ridge,
              const double *lo, const double *hi,
              double *beta, double *r, double *s, size_t maxit, double tol,
              size_t *sweeps, int *converged)
{
    size_t k = h->k;
    /* r = g - H beta, maintained incrementally. */
    for (size_t j = 0; j < k; ++j) {
        double hb = 0;
        const double *col = zag_column(h, j);
        for (size_t i = 0; i < k; ++i) hb += col[i] * beta[i];
        r[j] = g[j] - hb;
    }
    /* A step is measured against tol * (|b_j| + s_j), Dennis and Schnabel's
     * relative test, s_j = min(1, sqrt(H_00 / H_jj)) the coefficient that
     * moves the linear predictor by one in curvature-weighted root mean
     * square, relative to coordinate 0, the intercept (D26, #103). An
     * absolute test held a coefficient of 1e6 to below one ulp of it. The
     * cap at 1 keeps the intercept, indicator, step and spline coordinates
     * at least as tight as before, and so does s_j = 1 where H_jj <= H_00,
     * H_jj <= 0 or the ratio is not a positive number. */
    for (size_t j = 0; j < k; ++j) {
        double hjj = zag_diagonal(h, j), h00 = zag_diagonal(h, 0);
        double sj = (hjj > h00 && hjj > 0) ? sqrt(h00 / hjj) : 1.0;
        s[j] = (sj > 0 && sj <= 1) ? sj : 1.0;
    }
    size_t it = 0;
    int done = 0;
    while (it < maxit) {
        double delta = 0;
        for (size_t j = 0; j < k; ++j) {
            double hjj = zag_diagonal(h, j);
            double c = r[j] + hjj * beta[j]; /* g_j - sum_{i != j} H_ji beta_i */
            double b = coordinate_min(c, lasso[j], hjj + ridge[j]);
            if (b < lo[j]) b = lo[j];
            if (b > hi[j]) b = hi[j];
            double d = b - beta[j];
            if (d != 0) {
                zag_update_gradient(h, j, d, r);
                beta[j] = b;
                /* A NaN step is the largest, not one every test passes. */
                double rel = fabs(d) / (fabs(b) + s[j]);
                if (!(rel <= delta)) delta = rel;
            }
        }
        ++it;
        /* A non-finite coefficient cannot be swept back: stop (#66). */
        if (!isfinite(delta)) break;
        if (delta < tol) {
            done = 1;
            break;
        }
    }
    /* Converged only at finite coefficients (#66). */
    for (size_t j = 0; j < k; ++j)
        if (!isfinite(beta[j])) done = 0;
    *sweeps = it;
    *converged = done;
    double kkt = 0;
    for (size_t j = 0; j < k; ++j) {
        /* Smooth gradient is H beta - g = -r, plus the ridge term. fmax()
         * in kkt_violation() drops a NaN, so one is passed on here, and once
         * the maximum is NaN it stays NaN (#66). */
        double s = -r[j] + ridge[j] * beta[j];
        double v = isnan(s) || isnan(beta[j])
            ? NAN : kkt_violation(s, lasso[j], beta[j], lo[j], hi[j]);
        if (isnan(v) || v > kkt) kkt = v;
    }
    return kkt;
}
