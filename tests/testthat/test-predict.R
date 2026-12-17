test_that("predict matches predict.glm on both scales", {
  d <- fit_fixture(300L, 9L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                 offset = log(exposure), data = d)
  g <- glm_tight(y ~ a + x, family = poisson(), offset = log(exposure), data = d)
  new <- fit_fixture(50L, 10L)
  # predict.act_fit excludes the offset (a rate per unit exposure), while
  # predict.glm re-evaluates log(exposure) in newdata; subtract it here.
  expect_equal(unname(predict(fit, new, type = "link")),
               unname(predict(g, newdata = new, type = "link")) - log(new$exposure),
               tolerance = 1e-8)
  expect_equal(unname(predict(fit, new, type = "response")) * new$exposure,
               unname(predict(g, newdata = new, type = "response")), tolerance = 1e-8)
})

test_that("an unseen factor level in newdata is refused", {
  d <- fit_fixture(100L, 13L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = gaussian(), data = d)
  new <- d[1:3, ]; suppressWarnings(new$a[1] <- "zzz")
  expect_error(predict(fit, new), class = "zuactglm_error_data")
})

test_that("a newdata column missing for a term is a data error naming it (#84)", {
  withr::local_seed(84)
  n <- 300L
  d <- data.frame(x = runif(n), z = runif(n), region = factor(sample(c("n", "s"), n, TRUE)),
                  g = factor(sample(c("u", "v"), n, TRUE)), k = factor(sample(c("p", "q"), n, TRUE)))
  d$y <- rpois(n, exp(0.2 * d$x))
  fit <- act_fit(y ~ t_linear(x) + t_nominal(region) + t_spline(z, df = 5) +
                   t_inter(region, g) + t_fixed(k, relativities = c(p = 1, q = 1.2)),
                 family = poisson(), data = d)
  for (col in c("x", "z", "region", "g", "k")) {
    err <- expect_error(predict(fit, d[setdiff(names(d), col)]), class = "zuactglm_error_data")
    expect_match(conditionMessage(err), col, fixed = TRUE)
  }
})

test_that("predict() on zero rows is numeric(0) for every term kind (#84)", {
  withr::local_seed(84)
  n <- 300L
  d <- data.frame(x = runif(n), z = runif(n), a = factor(sample(c("n", "s", "w"), n, TRUE)),
                  o = factor(sample(c("l", "m", "h"), n, TRUE), levels = c("l", "m", "h")),
                  g = factor(sample(c("u", "v"), n, TRUE)), k = factor(sample(c("p", "q"), n, TRUE)))
  d$y <- rpois(n, exp(0.2 * d$x))
  fit <- act_fit(y ~ t_linear(x) + t_nominal(a) + t_fused(o) + t_spline(z, df = 5) +
                   t_inter(a, g) + t_fixed(k, relativities = c(p = 1, q = 1.2)),
                 family = poisson(), data = d, lambda = 0.1)
  for (type in c("link", "response", "relativity"))
    expect_identical(predict(fit, d[0, ], type = type), numeric(0))
})
