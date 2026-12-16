# Stage 7: act_lift() (lift and double-lift) and act_gini() (§5.3).

test_that("lift and double lift match a hand-computed small example", {
  d <- data.frame(
    a = factor(c("x", "x", "y", "y", "z", "z")),
    exposure = c(1, 1, 1, 1, 2, 2),
    y = c(1, 0, 2, 1, 1, 3)
  )
  fit <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  L <- act_lift(fit, d, g = 2L)
  mu <- predict(fit, d, type = "response")
  w <- rep(1, 6L)
  y <- d$y
  # hand computation: sort mu descending, first 3 rows in group 1
  o <- order(mu, decreasing = TRUE)
  g1 <- o[1:3]; g2 <- o[4:6]
  rate <- sum(y) / sum(w)
  expect_equal(L$lift$observed, c(sum(y[g1]), sum(y[g2])))
  expect_equal(L$lift$exposure, c(sum(w[g1]), sum(w[g2])))
  expect_equal(L$lift$lift,
               c((sum(y[g1]) / sum(w[g1])) / rate, (sum(y[g2]) / sum(w[g2])) / rate))
  expect_equal(L$lift$predicted, c(sum(mu[g1] * w[g1]), sum(mu[g2] * w[g2])))
  # double lift: lift within each (group, level) cell of the first factor term
  for (i in 1:2) for (lv in levels(d$a)) {
    idx <- which((seq_len(6L) %in% if (i == 1L) g1 else g2) & d$a == lv)
    if (sum(w[idx]) > 0)
      expect_equal(unname(L$double_lift[i, lv]), (sum(y[idx]) / sum(w[idx])) / rate)
  }
  expect_equal(dim(L$double_lift), c(2L, 3L))
})

test_that("lift and Gini equal a direct R implementation on random data", {
  d <- pricing_fixture(n = 300L, seed = 1234L)
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  mu <- predict(fit, d, type = "response")
  w <- d$exposure
  y <- d$y
  g <- 10L
  L <- act_lift(fit, d, g = g)
  exp_lift <- direct_lift(mu, y, w, g)
  expect_equal(L$lift$observed, exp_lift$observed)
  expect_equal(L$lift$exposure, exp_lift$exposure)
  expect_equal(L$lift$predicted, exp_lift$predicted, tolerance = 1e-12)
  expect_equal(L$lift$lift, exp_lift$lift, tolerance = 1e-12)
  expect_equal(act_gini(fit, d), direct_gini(mu * w, w), tolerance = 1e-12)
  # double lift cells agree with the direct formula
  o <- order(mu, decreasing = TRUE)
  grp <- integer(length(mu)); grp[o] <- ceiling(seq_along(mu) * g / length(mu))
  rate <- sum(y) / sum(w)
  for (i in seq_len(g)) for (lv in levels(d$a)) {
    idx <- which(grp == i & d$a == lv)
    if (sum(w[idx]) > 0)
      expect_equal(unname(L$double_lift[i, lv]), (sum(y[idx]) / sum(w[idx])) / rate,
                   tolerance = 1e-12)
  }
})

test_that("Gini matches a literal hand-computed value", {
  # s = 1,2,3,4 with unit weights: G = sum|si-sj| / (2 n^2 mean) = 20/80 = 0.25
  d <- data.frame(a = factor(c("p", "q", "r", "s")),
                  exposure = rep(1, 4),
                  y = c(1, 2, 3, 4))
  fit <- act_fit(y ~ t_nominal(a), family = gaussian(), data = d, lambda = 0)
  mu <- predict(fit, d, type = "response") # fitted values
  w <- rep(1, 4)
  expect_equal(direct_gini(mu * w, w),
               sum(abs(outer(mu, mu, "-"))) / (2 * sum(w)^2 * (sum(w * mu) / sum(w))),
               tolerance = 1e-12)
  expect_equal(act_gini(fit, d), direct_gini(mu * w, w), tolerance = 1e-12)
  expect_equal(unname(mu), c(1, 2, 3, 4), tolerance = 1e-10)
  expect_equal(act_gini(fit, d), 0.25, tolerance = 1e-10) # the literal value
})

test_that("lift arguments are validated", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0)
  expect_error(act_lift(fit, d, g = 1L), class = "zuactglm_error_data")
  expect_error(act_lift(fit, d, g = nrow(d) + 1L), class = "zuactglm_error_data")
  expect_error(act_lift(list(), d), class = "zuactglm_error_data")
  expect_error(act_gini(list(), d), class = "zuactglm_error_data")
  expect_error(act_gini(fit, d[0, ]), class = "zuactglm_error_data")
})

test_that("act_gini() scales to a large holdout (#29)", {
  withr::local_seed(8)
  n <- 100000L # pairwise n x n matrices would need 80 GB each
  d <- data.frame(a = factor(sample(letters[1:6], n, TRUE)),
                  exposure = runif(n, 0.2, 1))
  d$y <- rpois(n, 0.3 * d$exposure * exp(0.2 * as.integer(d$a)))
  fit <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0)
  mu <- predict(fit, d, type = "response")
  expect_equal(act_gini(fit, d), direct_gini(mu * d$exposure, d$exposure),
               tolerance = 1e-10)
})
