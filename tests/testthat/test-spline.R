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

test_that("a monotone spline bounds the B-spline coefficients on non-uniform x (#57)", {
  # x is sparse at the low end and dense at the high end, so the basis
  # columns' standard deviations vary along the basis. The first truth rises
  # then falls, the second rises steeply then falls gently.
  withr::local_seed(12)
  n <- 4000L
  x1 <- 10 * stats::runif(n)^(1 / 3)
  x2 <- 10 * stats::runif(n)^(1 / 2)
  cases <- list(
    data.frame(x = x1, y = stats::rpois(n, exp(ifelse(x1 < 4, -2 + 0.5 * x1, -0.3 * (x1 - 4))))),
    data.frame(x = x2, y = stats::rpois(n, exp(-2 + 0.4 * pmin(x2, 6) - 0.15 * pmax(x2 - 6, 0))))
  )
  for (d in cases) {
    ridge <- act_fit(y ~ t_spline(x, df = 10, monotone = "increasing"), family = poisson(),
                     data = d)
    free <- act_fit(y ~ t_spline(x, df = 10, monotone = "increasing", penalty = "none"),
                    family = poisson(), data = d)
    grid <- data.frame(x = seq(min(d$x), max(d$x), length.out = 1000))
    expect_true(all(diff(predict(ridge, grid)) >= -1e-10), label = "fitted curve non-decreasing")
    # Every first difference of the full coefficient vector, whose first
    # (dropped) coefficient is 0, is bounded.
    b <- c(0, unname(coef(ridge)[paste0("x[", 1:9, "]")]))
    expect_true(all(diff(b) >= -1e-12), label = "B-spline coefficients non-decreasing")
    # act_groups() reports the same differences, the first from the dropped
    # coefficient, and a difference held at zero as the constraint's.
    g <- act_groups(ridge)[[1]]
    expect_identical(g$first_diff, diff(b))
    expect_identical(g$type, ifelse(abs(diff(b)) <= 1e-8, "constraint", "free"))
    # At lambda = 0 the ridge is off: the same constrained maximum
    # likelihood fit, on the same coefficients, as with no penalty.
    expect_equal(ridge$deviance, free$deviance, tolerance = 1e-8)
    expect_equal(coef(ridge), coef(free), tolerance = 1e-6)
    expect_kkt(ridge)
  }
})

test_that("the spline ridge is the second-difference penalty on the B-spline coefficients (#57)", {
  withr::local_seed(57)
  n <- 500L
  d <- data.frame(x = 10 * stats::runif(n)^(1 / 3), w = stats::runif(n, 0.5, 1.5))
  d$y <- sin(d$x) + stats::rnorm(n, sd = 0.3)
  lam <- 5
  fit <- act_fit(y ~ t_spline(x, df = 8, weight = 2), family = gaussian(), weights = w,
                 data = d, lambda = lam)
  B <- splines::splineDesign(fit$structure[[1]]$knots, d$x, 4L)[, -1L]
  # One scale for the term: the mean of its columns' weighted variances
  # (for gaussian the null-fit weights are the prior weights).
  m <- colSums(d$w * B) / sum(d$w)
  s2 <- mean(colSums(d$w * B^2) / sum(d$w) - m^2)
  # Second differences of the full coefficient vector, its first entry 0.
  D <- diff(diag(8), differences = 2L)[, -1L]
  P <- matrix(0, 8, 8)
  P[-1, -1] <- 2 * s2 * crossprod(D)
  X <- cbind(1, B)
  # The penalised deviance sum(w (y - X b)^2) + lambda b'Pb is minimised at
  # (X'WX + lambda P) b = X'Wy.
  beta <- solve(crossprod(X, d$w * X) + lam * P, crossprod(X, d$w * d$y))
  expect_equal(unname(coef(fit)), as.vector(beta), tolerance = 1e-8)
  # At lambda = 0 a ridge spline has the unpenalised fit's coefficients.
  f0 <- act_fit(y ~ t_spline(x, df = 8), family = gaussian(), weights = w, data = d)
  g0 <- act_fit(y ~ t_spline(x, df = 8, penalty = "none"), family = gaussian(), weights = w,
                data = d)
  expect_equal(coef(f0), coef(g0), tolerance = 1e-8)
})

test_that("an unpenalised spline fits beside penalised terms (#67)", {
  withr::local_seed(12)
  n <- 1000L
  d <- data.frame(x = stats::runif(n), f = factor(sample(letters[1:3], n, TRUE)))
  d$y <- stats::rpois(n, exp(d$x))
  fit <- act_fit(y ~ t_spline(x, penalty = "none") + t_nominal(f, penalty = "lasso"),
                 family = poisson(), data = d)
  B <- splines::splineDesign(fit$structure[[1]]$knots, d$x, 4L)[, -1L]
  g <- glm(y ~ B + f, family = poisson(), data = d)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  # Beside a fused term, lasso by default, and with the penalty on.
  fused <- act_fit(y ~ t_spline(x, penalty = "none") + t_fused(f), family = poisson(),
                   data = d, lambda = 0.5)
  expect_kkt(fused)
  expect_identical(unname(coef(fused)[paste0("x[", 1:4, "]")]) != 0, rep(TRUE, 4))
})
