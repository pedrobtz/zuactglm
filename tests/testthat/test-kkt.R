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

test_that("a negative bound on a rising slope holds it at exactly 0, the fit without it (#88)", {
  withr::local_seed(88)
  d <- fit_fixture(600L, 88L)
  d$y <- stats::rpois(nrow(d), d$exposure * exp(-1 + 0.5 * d$x + 0.4 * (d$a == "b")))
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x, bound = "negative"), family = poisson(),
                 offset = log(exposure), data = d)
  expect_identical(unname(coef(fit)[["x"]]), 0)
  g <- glm(y ~ relevel(a, fit$structure[[1]]$base), family = poisson(), offset = log(exposure),
           data = d, control = glm.control(epsilon = 1e-12, maxit = 100))
  expect_equal(unname(coef(fit)[1:3]), unname(coef(g)), tolerance = 1e-8)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-10)
  # Unbounded, the slope is clearly positive, so the bound is what holds it.
  free <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(), offset = log(exposure),
                  data = d)
  expect_gt(coef(free)[["x"]], 0.3)
  expect_kkt(fit)
})
