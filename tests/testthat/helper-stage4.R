# Fixtures for stage 4 (fused and spline terms).
fused_fixture <- function(n = 400L, seed = 11L) {
  withr::local_seed(seed)
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  data.frame(
    y = rpois(n, exp(0.3 + 0.2 * as.integer(f))),
    f = f,
    x = rnorm(n),
    exposure = runif(n, 0.5, 1)
  )
}

spline_fixture <- function(n = 300L, seed = 7L) {
  withr::local_seed(seed)
  x <- runif(n, 0, 10)
  data.frame(
    y = rpois(n, exp(0.5 + sin(x / 2))),
    x = x,
    f = factor(sample(letters[1:4], n, TRUE)),
    exposure = runif(n, 0.5, 1)
  )
}

# Ordered factor whose most-exposed level (the default base) is mid-order:
# true effects a = 0.8, b = c = 0, d = 0.4, e = 0.8, so a fused fit should
# merge b with the base c and keep a apart (#24).
fused_midbase_fixture <- function(n = 2000L, seed = 1L) {
  withr::local_seed(seed)
  lv <- letters[1:5]
  f <- factor(sample(lv, n, TRUE, prob = c(.15, .15, .4, .15, .15)),
              levels = lv, ordered = TRUE)
  eff <- c(a = 0.8, b = 0, c = 0, d = 0.4, e = 0.8)
  d <- data.frame(f = f, exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.3 * d$exposure * exp(eff[as.character(f)]))
  d
}

# TRUE when every group of an act_groups() table is one run of adjacent
# levels in level order.
groups_contiguous <- function(tab, levels) {
  grp <- tab$group[match(levels, tab$level)]
  all(vapply(unique(grp), function(k) all(diff(which(grp == k)) == 1L), TRUE))
}

# Coefficients of the first (fused) term of a fit in level order, the base
# at its own position with 0.
fused_level_coefs <- function(fit, var = "f") {
  st <- fit$structure[[1]]
  vapply(st$levels, function(lv)
    if (lv == st$base) 0 else fit$coefficients[[paste0(var, " ", lv)]], numeric(1))
}
