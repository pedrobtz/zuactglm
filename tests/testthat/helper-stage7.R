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

# Reference FNV-1a-64, written independently of the package: the state is
# eight bytes (least significant first) and the multiply by the FNV prime
# 2^40 + 0x1b3 is done as h * 0x1b3 + (h << 40), byte by byte with carries.
fnv1a64_ref <- function(bytes) {
  h <- c(0x25, 0x23, 0x22, 0x84, 0xe4, 0x9c, 0xf2, 0xcb) # cbf29ce484222325
  for (b in as.integer(bytes)) {
    h[1] <- bitwXor(as.integer(h[1]), b)
    m <- h * 0x1b3
    m[6:8] <- m[6:8] + h[1:3] # h << 40: byte i moves to byte i + 5
    carry <- 0
    for (i in 1:8) { v <- m[i] + carry; h[i] <- v %% 256; carry <- v %/% 256 }
  }
  paste(sprintf("%02x", as.integer(rev(h))), collapse = "")
}

# The tariff hash recomputed from a coefficient vector: FNV-1a-64 over the
# little-endian IEEE-754 bytes of the doubles, in order.
hash_coef_vec <- function(coef) {
  fnv1a64_ref(writeBin(as.numeric(coef), raw(), size = 8L, endian = "little"))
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
