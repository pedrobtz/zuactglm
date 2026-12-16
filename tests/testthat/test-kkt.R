test_that("every fit satisfies the KKT conditions, recomputed in R", {
  d <- fit_fixture()
  fits <- list(
    act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
            offset = log(exposure), data = d),
    act_fit(y ~ t_nominal(a, penalty = "lasso") + t_linear(x, penalty = "lasso"),
            family = poisson(), offset = log(exposure), data = d, lambda = 0.5),
    act_fit(y ~ t_nominal(a, penalty = "ridge") + t_linear(x, penalty = "ridge"),
            family = gaussian(), data = d, lambda = 2),
    act_fit(y ~ t_nominal(a) + t_linear(x, bound = "positive"),
            family = gaussian(), data = d, lambda = 0)
  )
  for (fit in fits) expect_kkt(fit)
})

test_that("a sign-bounded coefficient whose unconstrained optimum is negative sits at 0", {
  withr::local_seed(16)
  d <- fit_fixture(200L, 21L)
  d$y <- -d$x + rnorm(nrow(d), 0, 0.1) # unconstrained x coefficient is negative
  fit <- act_fit(y ~ t_linear(x, bound = "positive"), family = gaussian(), data = d)
  expect_equal(unname(coef(fit)[["x"]]), 0)
  expect_kkt(fit)
})
