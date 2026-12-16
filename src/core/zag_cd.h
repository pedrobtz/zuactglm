#ifndef ZAG_CD_H
#define ZAG_CD_H

#include <stddef.h>

/* Minimise 0.5 b'Hb - g'b + sum_j (lasso[j] |b_j| + 0.5 ridge[j] b_j^2)
 * subject to lo[j] <= b_j <= hi[j], by cyclic coordinate descent on the
 * dense column-major Hessian H. beta is the start and the result; r is
 * caller-owned scratch of length k. At most maxit sweeps run; the solve
 * stops after the first sweep whose largest coordinate step is below tol.
 * *sweeps receives the number of sweeps run and *converged is 1 when that
 * stop was reached, 0 when maxit ran out first (#37). Returns the largest
 * KKT violation, 0 at the solution. */
double zag_cd(size_t k, const double *h, const double *g,
              const double *lasso, const double *ridge,
              const double *lo, const double *hi,
              double *beta, double *r, size_t maxit, double tol,
              size_t *sweeps, int *converged);

#endif
