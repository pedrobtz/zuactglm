# Stage 4: t_spline() B-spline terms, second-difference ridge, monotone bounds.

test_that("with penalty off, fitted values equal glm() on the same splineDesign basis", {
  d <- spline_fixture()
  f <- act_fit(y ~ t_spline(x, df = 6, penalty = "none") + t_nominal(f),
               family = poisson(), offset = log(exposure), data = d)
  B <- splines::splineDesign(f$structure[[1]]$knots, d$x, 4L)
  g <- glm(y ~ B + f, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f, d)),
               unname(g$linear.predictors) - log(d$exposure), tolerance = 1e-8)
})

test_that("the ridge penalty smooths the fitted curve", {
  d <- spline_fixture()
  f0 <- act_fit(y ~ t_spline(x, df = 8, penalty = "none") + t_nominal(f),
                family = poisson(), offset = log(exposure), data = d)
  f1 <- act_fit(y ~ t_spline(x, df = 8) + t_nominal(f),
                family = poisson(), offset = log(exposure), data = d, lambda = 1)
  grid <- seq(0, 10, length.out = 50)
  nd <- data.frame(x = grid, f = factor("a", levels = levels(d$f)),
                   y = 1, exposure = 1)
  rough <- function(c) sum(diff(c, differences = 2L)^2)
  expect_lt(rough(predict(f1, nd, type = "link")),
            rough(predict(f0, nd, type = "link")))
  # The dense B-spline block is ill-conditioned: coordinate descent needs
  # more than a thousand sweeps here, and stopping it short used to leave a
  # KKT violation above 1e-8 (#37).
  expect_kkt(f1)
})

test_that("monotone spline: fitted curve is monotone, KKT holds, ties reported", {
  d <- spline_fixture()
  d$y <- rpois(nrow(d), exp(0.2 + 0.05 * d$x)) # increasing in x
  f <- act_fit(y ~ t_spline(x, df = 6, monotone = "increasing") + t_nominal(f),
               family = poisson(), offset = log(exposure), data = d, lambda = 0.05)
  # Monotonicity is a property on the data range; beyond the boundary knots
  # splineDesign extrapolates, which is not part of the constraint.
  grid <- seq(min(d$x), max(d$x), length.out = 50)
  nd <- data.frame(x = grid, f = factor("a", levels = levels(d$f)),
                   y = 1, exposure = 1)
  curve <- predict(f, nd, type = "link")
  expect_true(all(diff(curve) >= -1e-8), label = "fitted curve non-decreasing")
  expect_kkt(f)
  g <- act_groups(f)
  expect_length(g, 1L)
  expect_true(any(g[[1]]$type == "constraint"), label = "bound-tied pair reported")
})

test_that("predict() rebuilds the stored basis on new data", {
  d <- spline_fixture()
  f <- act_fit(y ~ t_spline(x, df = 6) + t_nominal(f),
               family = poisson(), offset = log(exposure), data = d, lambda = 0.1)
  nd <- d[1:20, ]
  p <- predict(f, nd)
  expect_equal(unname(p), unname(predict(f, d)[1:20]), tolerance = 1e-10)
})

test_that("bad spline arguments are refused", {
  d <- spline_fixture()
  expect_error(act_fit(y ~ t_spline(x, df = 3), family = poisson(), data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(y ~ t_spline(x, df = .Machine$integer.max + 1),
                       family = poisson(), data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(y ~ t_spline(x, df = Inf), family = poisson(), data = d),
               class = "zuactglm_error_data")
})
