#ifndef ZAG_CD_H
#define ZAG_CD_H

#include <stddef.h>

/* Minimise 0.5 b'Hb - g'b + sum_j (lasso[j] |b_j| + 0.5 ridge[j] b_j^2)
 * subject to lo[j] <= b_j <= hi[j], by cyclic coordinate descent on the
 * dense column-major Hessian H. beta is the start and the result; r is
 * caller-owned scratch of length k. At most maxit sweeps run; the solve
 * stops after the first sweep whose largest coordinate step is below tol.
 * *sweeps receives the number of sweeps run and *converged is 1 when that
 * stop was reached, 0 when maxit ran out first (#37). A coordinate with no
 * curvature (H_jj + ridge[j] <= 0) takes the projection of 0 onto
 * [lo[j], hi[j]]; a non-finite input or coefficient ends the solve with
 * *converged 0 (#66). Returns the largest KKT violation, 0 at the solution,
 * NaN when a coefficient or its gradient is NaN. */
double zag_cd(size_t k, const double *h, const double *g,
              const double *lasso, const double *ridge,
              const double *lo, const double *hi,
              double *beta, double *r, size_t maxit, double tol,
              size_t *sweeps, int *converged);

#endif
