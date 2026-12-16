# Fixtures for missing factor values in fused terms (#41, D28).

# An ordered factor of bands 9..13, declared in numeric order (so the string
# sort "10" < ... < "9" is not it), with about 8 % of rows missing. eff gives
# the bands' log effects and miss the effect of a missing value; the base,
# the most exposed band, is "11".
missing_fixture <- function(n = 3000L, seed = 41L, miss = 0,
                            eff = c("9" = 0.6, "10" = 0.3, "11" = 0, "12" = 0, "13" = 0.5)) {
  withr::local_seed(seed)
  lev <- names(eff)
  f <- factor(sample(lev, n, TRUE, prob = c(.15, .2, .35, .2, .1)), levels = lev,
              ordered = TRUE)
  na <- stats::runif(n) < 0.08
  lp <- unname(eff[as.character(f)])
  lp[na] <- miss
  f[na] <- NA
  d <- data.frame(f = f, exposure = stats::runif(n, 0.5, 1))
  d$y <- stats::rpois(n, 0.3 * d$exposure * exp(lp))
  d
}

# The penalised deviance of a one-term Poisson fused fit with a (missing)
# level, written from D28 by hand: deviance + 2 λ Σ w |step|, the steps being
# the differences of adjacent bands in declared order and γ = β(missing) −
# β(base), with weights √(π_a + π_b) from the exposure shares (the null-fit
# IRLS weights of a Poisson log-link fit with offset log(exposure)). b0 is
# the intercept and beta the coefficient of every level of lev, base and
# (missing) included.
missing_objective <- function(d, lev, base, lambda, b0, beta) {
  f <- as.character(d$f)
  f[is.na(f)] <- "(missing)"
  eta <- b0 + beta[f] + log(d$exposure)
  dev <- sum(stats::poisson()$dev.resids(d$y, exp(eta), rep(1, nrow(d))))
  ex <- tapply(d$exposure, factor(f, levels = c(lev, "(missing)")), sum)
  pi <- ex / sum(ex)
  steps <- diff(beta[lev])
  w <- sqrt(pi[lev][-1] + pi[lev][-length(lev)])
  gamma <- beta[["(missing)"]] - beta[[base]]
  wg <- sqrt(pi[["(missing)"]] + pi[[base]])
  dev + 2 * lambda * (sum(w * abs(steps)) + wg * abs(gamma))
}

# Every direction that moves one step (or γ, or the intercept) by ±h raises
# missing_objective() at the fit's coefficients: the fit minimises the
# objective D28 defines, not one with (missing) on the chain.
expect_missing_optimum <- function(fit, d, lambda, h = 1e-4) {
  st <- fit$structure[[1]]
  lev <- setdiff(st$levels, "(missing)")
  beta <- stats::setNames(numeric(length(st$levels)), st$levels)
  for (lv in setdiff(st$levels, st$base)) beta[[lv]] <- fit$coefficients[[paste0("f ", lv)]]
  b0 <- fit$coefficients[["(Intercept)"]]
  obj <- function(b0, beta) missing_objective(d, lev, st$base, lambda, b0, beta)
  at <- obj(b0, beta)
  p <- match(st$base, lev)
  dirs <- list()
  for (j in seq_along(lev)[-p]) { # moving the step between lev[j] and its neighbour toward the base
    v <- stats::setNames(numeric(length(beta)), names(beta))
    side <- if (j > p) seq(j, length(lev)) else seq_len(j)
    v[lev[side]] <- 1
    dirs[[length(dirs) + 1L]] <- v
  }
  v <- stats::setNames(numeric(length(beta)), names(beta))
  v[["(missing)"]] <- 1
  dirs[[length(dirs) + 1L]] <- v
  worst <- Inf
  for (v in dirs) for (s in c(-h, h)) worst <- min(worst, obj(b0, beta + s * v) - at)
  for (s in c(-h, h)) worst <- min(worst, obj(b0 + s, beta) - at)
  expect_gt(worst, -1e-9)
}
