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
  g <- glm_tight(y ~ relevel(a, fit$structure[[1]]$base), family = poisson(), offset = log(exposure),
                 data = d)
  expect_equal(unname(coef(fit)[1:3]), unname(coef(g)), tolerance = 1e-8)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-10)
  # Unbounded, the slope is clearly positive, so the bound is what holds it.
  free <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(), offset = log(exposure),
                  data = d)
  expect_gt(coef(free)[["x"]], 0.3)
  expect_kkt(fit)
})

test_that("every act_fit() of the tests goes through the independent oracle (#91)", {
  # setup-kkt.R binds act_fit to the checked wrapper for the whole run, in
  # the namespace the tests and the package's own calls resolve it from.
  expect_identical(act_fit, checked_act_fit)
  expect_identical(get("act_fit", envir = asNamespace("zuactglm")), checked_act_fit)
  d <- fit_fixture(300L, 91L)
  fit <- act_fit(y ~ t_nominal(a, penalty = "lasso") + t_linear(x, penalty = "ridge"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 0.5)
  expect_s3_class(fit, "act_fit")
  # The fit's call is the caller's, so its data are found again (D37).
  expect_identical(fit$call_env, environment())
})

test_that("the oracle rebuilds the gradient from the data, not from the fit's stored system (#91)", {
  withr::local_seed(91)
  d <- fit_fixture(500L, 91L)
  d$o <- factor(d$b, levels = LETTERS[1:4], ordered = TRUE)
  d$y <- stats::rpois(nrow(d), d$exposure * exp(-1 + 0.4 * d$x + 0.2 * as.integer(d$o)))
  fit <- act_fit(y ~ t_nominal(a, penalty = "lasso") + t_linear(x, penalty = "ridge") +
                   t_fused(o, monotone = "increasing") + t_spline(v, df = 5),
                 family = poisson(), offset = log(exposure), data = d, lambda = 0.3)
  base <- kkt_check(fit)
  expect_true(base$names_ok)
  expect_lt(base$rel, 1e-6)
  expect_lt(base$unit_diff, 1e-6)
  # The stored system is the solver's own; altering it changes nothing the
  # oracle reads.
  stored <- fit
  stored$hessian[] <- 0; stored$rhs[] <- 1; stored$lasso[] <- 0; stored$ridge[] <- 0
  stored$quad <- NULL; stored$lower[] <- -Inf; stored$upper[] <- Inf
  expect_identical(kkt_check(stored), base)
  # A fit that minimises another λ, or with a coefficient moved, is not
  # optimal for the model; unit weights other than §6.4's are seen.
  other <- fit; other$lambda <- 2 * fit$lambda
  expect_gt(kkt_check(other)$rel, 1e-3)
  moved <- fit; moved$coefficients[["x"]] <- moved$coefficients[["x"]] * (1 + 1e-4)
  expect_gt(kkt_check(moved)$rel, 1e-5)
  scaled <- fit; scaled$scale_weights <- scaled$scale_weights * 2
  expect_gt(kkt_check(scaled)$unit_diff, 0.4)
  # A step against the monotone bound is infeasible, however small.
  st <- fit$structure[[3]]
  lv <- setdiff(st$levels, st$base)
  bad <- fit
  bad$coefficients[[paste0("o ", lv[length(lv)])]] <-
    bad$coefficients[[paste0("o ", lv[length(lv) - 1L])]] - 1e-6
  expect_identical(kkt_check(bad)$rel, Inf)
})

test_that("the stored residual is measured against the column's scale (#129)", {
  withr::local_seed(1)
  n <- 2000L
  z <- stats::rnorm(n)
  d <- data.frame(x1 = 1e4 * (z + 0.05 * stats::rnorm(n)),
                  x2 = 1e4 * (z + 0.05 * stats::rnorm(n)), expo = stats::runif(n, 0.2, 1))
  d$y <- stats::rpois(n, d$expo * exp(-2 + 0.3e-4 * d$x1 + 0.2e-4 * d$x2))
  fit <- act_fit_unchecked(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso"),
                           poisson(), offset = log(expo), data = d, lambda = 0.02)
  # At the optimum the solver's residual is large in gradient units, which
  # the covariates' scale of 1e4 multiplies, and small measured against it.
  st <- kkt_stored(fit)
  expect_gt(fit$kkt, 1e-8)
  expect_gt(st$abs, 1e-8)
  expect_lte(st$rel, 1e-8)
  expect_lt(st$s_min, 1e-3)
  expect_kkt(fit)
  # A coefficient moved by 1e-6 of itself fails the measure.
  moved <- fit
  moved$coefficients[["x1"]] <- moved$coefficients[["x1"]] * (1 + 1e-6)
  expect_gt(kkt_stored(moved)$rel, 1e-6)
  # Unscaled, where no column's curvature is far above the intercept's, the
  # measure is near the absolute residual, which meets 1e-8 itself.
  d1 <- transform(d, x1 = x1 / 1e4, x2 = x2 / 1e4)
  fit1 <- act_fit_unchecked(y ~ t_linear(x1, penalty = "lasso") +
                              t_linear(x2, penalty = "lasso"),
                            poisson(), offset = log(expo), data = d1, lambda = 0.02)
  st1 <- kkt_stored(fit1)
  expect_gt(st1$s_min, 0.5)
  expect_lte(st1$rel, st1$abs)
  expect_lte(st1$abs, 1e-8)
})
