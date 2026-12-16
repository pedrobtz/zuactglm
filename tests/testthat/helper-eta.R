# The linear predictor computed in R in the C core's order of operations
# (zag_eta): term by term, each product rounded before it is added, a spline
# block's products summed in column order from zero. The oracle for the C
# entry point, which must match it to the bit (#39).
eta_reference <- function(enc, beta, base) {
  eta <- base
  for (j in seq_along(enc$specs)) {
    s <- enc$specs[[j]]
    b0 <- enc$offsets[j]
    if (s$kind == "linear") {
      eta <- eta + beta[b0 + 1L] * s$values
    } else if (s$kind == "spline") {
      dot <- 0
      for (c in seq_len(enc$widths[j])) dot <- dot + s$block[, c] * beta[b0 + c]
      eta <- eta + dot
    } else {
      sel <- s$codes > 0L
      eta[sel] <- eta[sel] + beta[b0 + s$codes[sel]]
    }
  }
  eta
}

# Data for an encoding with every term kind the engine builds, over more
# rows than one C block (1024); fx gives a fixed offset.
eta_fixture <- function(n = 2600L, seed = 39L) {
  withr::local_seed(seed)
  d <- data.frame(
    x = rnorm(n), v = runif(n, 1, 9),
    a = factor(sample(letters[1:4], n, TRUE)),
    o = factor(sample(1:6, n, TRUE), ordered = TRUE),
    b = factor(sample(c("p", "q", "r"), n, TRUE)),
    fx = factor(sample(c("u", "w"), n, TRUE)),
    exposure = runif(n, 0.2, 1)
  )
  d$y <- rpois(n, d$exposure * exp(0.2 * d$x))
  d
}
eta_form <- y ~ t_linear(x) + t_nominal(a) + t_fused(o) + t_spline(v, df = 6) +
  t_inter(a, b)

# The fixture encoded as act_fit() encodes it, with the offsets a t_fixed()
# term would add, so include_fixed is exercised.
encode_eta_fixture <- function(d) {
  terms <- zuactglm:::act_parse_terms(eta_form, environment(eta_form))
  enc <- zuactglm:::act_encode(terms, NULL, d, environment(eta_form), log(d$exposure),
                               rep(1, nrow(d)))
  enc$fixed_offset <- unname(log(c(u = 1, w = 1.5))[as.character(d$fx)])
  enc
}
