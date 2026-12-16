# #39: a warm start begins IRLS at its own coefficients, a path or a CV fold
# carries each λ's solution and last quadratic into the next λ, and every
# fit still solves its own problem.

test_that("a fit started at its own solution converges in one IRLS step (#39)", {
  d <- fit_fixture(600L, 39L)
  forms <- list(
    y ~ t_nominal(a, penalty = "lasso") + t_linear(x, penalty = "lasso") + t_linear(v),
    # Split-coded: start is in level space and mapped to the δ basis.
    y ~ t_fused(b, monotone = "increasing") + t_linear(x, penalty = "lasso")
  )
  for (form in forms) {
    fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 0.5)
    expect_gt(fit$n_iter, 1L)
    again <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                     lambda = 0.5, start = coef(fit))
    expect_identical(again$n_iter, 1L)
    expect_equal(unname(coef(again)), unname(coef(fit)), tolerance = 1e-10)
    expect_kkt(again)
  }
})

test_that("a start whose deviance is not finite begins at the family's start (#39)", {
  d <- fit_fixture(400L, 40L)
  form <- y ~ t_nominal(a) + t_linear(x, penalty = "lasso")
  ref <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 0.2)
  bad <- coef(ref)
  bad[["(Intercept)"]] <- 800 # exp(800) overflows, so the start's deviance is not finite
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 0.2,
                 start = bad)
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-8)
  expect_kkt(fit)
})

test_that("every λ of a warm-started path solves its own problem (#39)", {
  d <- path_fixture()
  forms <- list(
    y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
      t_linear(x3, penalty = "lasso"),
    y ~ t_linear(x1, penalty = "lasso") + t_spline(x2, df = 6) + t_linear(x3)
  )
  for (form in forms) {
    p <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "path", nlambda = 12)
    pth <- act_path(p)
    # Oracle: each λ fitted on its own from the family's start.
    for (i in seq_along(pth$lambda)) {
      one <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                     lambda = pth$lambda[i])
      expect_equal(unname(pth$coefficients[, i]), unname(one$coefficients),
                   tolerance = 1e-8, label = sprintf("path column %d", i))
      expect_equal(pth$deviance[i], one$deviance, tolerance = 1e-12)
    }
    expect_kkt(p)
  }
})

test_that("a cross-validated fit's warm refit solves its own problem (#39)", {
  # The folds' warm paths are checked against cold per-fold fits in
  # test-cv.R; here the refit at the chosen λ, started from the path.
  d <- cv_fixture()
  form <- y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
    t_linear(x3, penalty = "lasso")
  cv <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                lambda = "cv", group = g, k = 3L, nlambda = 8)
  expect_kkt(cv)
  one <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = cv$lambda)
  expect_equal(unname(coef(cv)), unname(coef(one)), tolerance = 1e-8)
  expect_equal(cv$deviance, one$deviance, tolerance = 1e-12)
})
