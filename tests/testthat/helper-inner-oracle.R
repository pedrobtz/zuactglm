# Brute-force oracle (design D16) for the penalised inner problem: enumerate
# every pattern of per-coordinate states (at lower bound, at upper bound,
# exactly zero, free positive, free negative), solve the reduced quadratic for
# the free coordinates, keep pattern-consistent feasible solutions, and
# return the one with the smallest objective. Exact for small k.
inner_oracle <- function(H, g, lasso, ridge, lo, hi) {
  k <- length(g)
  states <- c("lo", "hi", "zero", "pos", "neg")
  best <- Inf; best_beta <- rep(NA_real_, k)
  grid <- expand.grid(rep(list(states), k), stringsAsFactors = FALSE)
  obj <- function(b) {
    0.5 * sum(b * (H %*% b)) - sum(g * b) +
      sum(lasso * abs(b)) + 0.5 * sum(ridge * b^2)
  }
  for (r in seq_len(nrow(grid))) {
    st <- unlist(grid[r, ], use.names = FALSE)
    # "at bound" states need a finite bound to be meaningful.
    if (any(st == "lo" & !is.finite(lo)) || any(st == "hi" & !is.finite(hi))) next
    fixed <- st %in% c("lo", "hi", "zero")
    beta <- numeric(k)
    beta[st == "lo"] <- lo[st == "lo"]
    beta[st == "hi"] <- hi[st == "hi"]
    free <- which(st %in% c("pos", "neg"))
    if (length(free)) {
      s <- ifelse(st[free] == "pos", 1, -1)
      HF <- H[free, free, drop = FALSE]
      diag(HF) <- diag(HF) + ridge[free]
      # Coordinates held at a non-zero bound move to the right-hand side.
      rhs <- g[free] - lasso[free] * s -
        as.vector(H[free, -free, drop = FALSE] %*% beta[-free])
      beta[free] <- solve(HF, rhs)
      # pattern consistency: signs and bounds
      if (any(sign(beta[free]) != s) || any(beta[free] < lo[free]) ||
          any(beta[free] > hi[free])) next
    }
    if (any(beta < lo - 1e-12) || any(beta > hi + 1e-12)) next
    v <- obj(beta)
    if (!is.finite(v)) next
    if (v < best) { best <- v; best_beta <- beta }
  }
  list(beta = best_beta, objective = best)
}
