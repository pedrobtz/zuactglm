# Independent KKT check for an act_fit object, recomputed in R from the stored
# inner system: the smooth gradient H beta - rhs must lie in the penalty's
# subdifferential plus the bound's normal cone, per coordinate.
# tol_recomp is looser than tol because recomputing in R re-solves
# solve(map, beta) under the platform's BLAS and the coordinate-descent
# residual at a kink is only accurate to ~1e-8; the stored C-side residual
# is checked at tol itself.
expect_kkt <- function(fit, tol = 1e-8, tol_recomp = 1e-6) {
  beta <- fit$coefficients
  # The stored system is in solver space; coefficients are in level space.
  c <- if (is.null(fit$map)) beta else as.vector(solve(fit$map, beta))
  H <- fit$hessian
  if (!is.null(fit$quad)) H <- H + fit$quad
  s <- as.vector(H %*% c - fit$rhs) # smooth gradient
  la <- fit$lasso; ri <- fit$ridge
  lo <- fit$lower; hi <- fit$upper
  viol <- numeric(length(c))
  for (j in seq_along(c)) {
    sj <- s[j] + ri[j] * c[j]
    b <- c[j]
    if (b > lo[j] && b < hi[j]) {
      viol[j] <- if (b == 0) max(0, abs(sj) - la[j]) else abs(sj + la[j] * sign(b))
    } else if (b >= hi[j]) {
      viol[j] <- if (b == 0) max(0, sj - la[j]) else max(0, sj + la[j] * sign(b))
    } else {
      viol[j] <- if (b == 0) max(0, -la[j] - sj) else max(0, -(sj + la[j] * sign(b)))
    }
  }
  # The recomputation in R uses a different BLAS than the C solver on some
  # platforms (macOS Accelerate, clang containers), so its round-off scales
  # with the gradient magnitude: compare a per-coordinate relative
  # violation, not an absolute one. The stored C-side residual stays
  # absolute, as the solver computed it.
  scale <- 1 + abs(s) + la
  cond <- if (is.null(fit$map)) NA_real_ else kappa(fit$map)
  expect_true(max(viol / scale) <= tol_recomp,
              label = sprintf("kkt recomputed in R (max rel viol %.3g, max abs %.3g, cond(map) %.3g)",
                              max(viol / scale), max(viol), cond))
  expect_true(fit$kkt <= tol,
              label = sprintf("kkt stored in fit (%.3g)", fit$kkt))
  invisible(max(viol))
}
