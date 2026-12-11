# Independent KKT check for an act_fit object, recomputed in R from the stored
# inner system: the smooth gradient H beta - rhs must lie in the penalty's
# subdifferential plus the bound's normal cone, per coordinate.
expect_kkt <- function(fit, tol = 1e-8) {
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
  expect_true(max(viol) <= tol, label = "kkt recomputed in R")
  expect_true(fit$kkt <= tol, label = "kkt stored in fit")
  invisible(max(viol))
}
