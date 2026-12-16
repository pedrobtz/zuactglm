# Fixtures for stage 7 (pricing outputs and tariff export). Shared fixtures and
# formulas live here because test_dir shuffles test files.

# Factor-only Poisson pricing fixture: two nominal terms, one penalised, so a
# tariff export can be repriced from the tables alone.
pricing_fixture <- function(n = 400L, seed = 99L) {
  set.seed(seed)
  d <- data.frame(
    a = factor(sample(letters[1:4], n, TRUE)),
    b = factor(sample(LETTERS[1:3], n, TRUE)),
    exposure = runif(n, 0.5, 1)
  )
  d$y <- rpois(n, 0.3 * d$exposure * exp(0.4 * (d$a == "c") - 0.3 * (d$b == "B")))
  d
}
pricing_form <- y ~ t_nominal(a, penalty = "lasso") + t_nominal(b)

# Fused fixture whose base level merges with neighbours at lambda = 60
# (groups 1 1 1 2 3: a, b merged with the base c).
fused_pricing_fixture <- function(n = 400L, seed = 11L) {
  set.seed(seed)
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  data.frame(y = rpois(n, exp(0.3 + 0.2 * as.integer(f))),
             f = f, exposure = runif(n, 0.5, 1))
}
fused_pricing_form <- y ~ t_fused(f)

# A penalised factor-only fit on the pricing fixture, for the tariff tests.
tariff_fixture_fit <- function() {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  list(fit = fit, d = d)
}

# Independent two-lane FNV-1a (64-bit) hash over the raw little-endian bytes of
# a numeric vector, written out here rather than shared with the package.
hash_coef_vec <- function(coef) {
  raw <- writeBin(as.numeric(coef), raw(), size = 8L, endian = "little")
  lane <- function(bytes) {
    h <- 2166136261
    for (b in bytes) h <- (h * 16777619 + as.numeric(as.integer(b))) %% 4294967296
    h
  }
  hex8 <- function(h) { # exact for 0 <= h < 2^32; %x rejects doubles in R >= 4.3
    d <- "0123456789abcdef"
    out <- character(8L)
    for (i in 8:1) { out[i] <- substr(d, h %% 16 + 1, h %% 16 + 1); h <- h %/% 16 }
    paste0(out, collapse = "")
  }
  paste0(hex8(lane(raw)), hex8(lane(rev(raw))))
}

# Direct R implementation of the exposure-weighted lift table (deciles of the
# predicted response, largest first), independent of act_lift().
direct_lift <- function(mu, y, w, g) {
  n <- length(mu)
  o <- order(mu, decreasing = TRUE)
  grp <- integer(n)
  grp[o] <- ceiling(seq_len(n) * g / n)
  out <- data.frame(group = seq_len(g))
  out$n <- as.integer(tabulate(grp, nbins = g))
  out$exposure <- as.numeric(rowsum(w, grp))
  out$observed <- as.numeric(rowsum(y, grp))
  out$predicted <- as.numeric(rowsum(mu * w, grp))
  out$lift <- (out$observed / out$exposure) / (sum(y) / sum(w))
  out
}

# Direct R implementation of the weighted Gini of the predicted claim cost
# s = mu * w, via the sorted Lorenz curve, independent of act_gini().
direct_gini <- function(s, w) {
  o <- order(s)
  s <- s[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  cs <- cumsum(w * s) / sum(w * s)
  prev_cw <- c(0, cw[-length(cw)])
  prev_cs <- c(0, cs[-length(cs)])
  1 - sum((cw - prev_cw) * (cs + prev_cs))
}

# Nominal lasso fixture: at lambda = 20 the lasso sets level d to zero (the
# base is a, the most exposed level), so the refit must merge d into a (#25).
nominal_drop_fixture <- function(n = 2000L, seed = 99L) {
  withr::local_seed(seed)
  d <- data.frame(a = factor(sample(letters[1:4], n, TRUE, prob = c(.4, .2, .2, .2))),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.3 * d$exposure * exp(0.6 * (d$a == "c")))
  d
}
