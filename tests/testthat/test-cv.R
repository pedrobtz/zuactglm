# Stage 5: grouped CV selection — the chosen λ is the arg-min (or 1-SE) of

test_that("lambda = \"cv\" picks the arg-min of the stored CV deviance", {
  d <- cv_fixture()
  form <- y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
    t_linear(x3, penalty = "lasso")
  k <- 5L; nlam <- 8L
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = g, k = k, nlambda = nlam)
  cv <- fit$cv
  expect_equal(nrow(cv), nlam)
  expect_equal(fit$lambda, cv$lambda[which.min(cv$deviance)])
  # Recompute the per-fold deviances independently from per-fold fits.
  dev_mat <- cv_fold_deviances(fit, d, form, k)
  expect_equal(unname(cv$deviance), unname(rowMeans(dev_mat)), tolerance = 1e-6)
  expect_equal(unname(as.matrix(cv$fold)), unname(dev_mat), tolerance = 1e-6)
  # The standard error of the mean over the k folds (#88).
  expect_equal(unname(cv$se), apply(dev_mat, 1L, stats::sd) / sqrt(k), tolerance = 1e-6)
})

test_that("rule = \"1se\" picks the largest λ within one SE of the minimum", {
  d <- cv_weak_fixture() # weak signal: the CV curve has an interior minimum
  form <- y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
    t_linear(x3, penalty = "lasso")
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = g, k = 5L, nlambda = 10L, rule = "1se")
  cv <- fit$cv
  imin <- which.min(cv$deviance)
  within <- which(cv$deviance <= cv$deviance[imin] + cv$se[imin])
  expect_equal(fit$lambda, cv$lambda[min(within)]) # grid descends: largest λ
  expect_gt(fit$lambda, cv$lambda[imin])
  # The same choice from the per-fold fits alone, not from the stored se (#88).
  dev_mat <- cv_fold_deviances(fit, d, form, 5L)
  mean_dev <- rowMeans(dev_mat)
  se <- apply(dev_mat, 1L, stats::sd) / sqrt(5)
  i0 <- which.min(mean_dev)
  expect_equal(fit$lambda, fit$path$lambda[min(which(mean_dev <= mean_dev[i0] + se[i0]))])
})

test_that("lambda = \"cv\" without a group is refused", {
  d <- cv_fixture(100L)
  expect_error(act_fit(y ~ t_linear(x1, penalty = "lasso"), family = poisson(),
                       offset = log(exposure), data = d, lambda = "cv"),
               class = "zuactglm_error_data")
})

test_that("a cross-validation fold with no kept rows is refused (#70)", {
  withr::local_seed(14)
  n <- 600L
  d <- data.frame(id = rep(1:6, each = 100L), x = rnorm(n))
  d$y <- rpois(n, exp(0.3 * d$x))
  form <- y ~ t_linear(x, penalty = "lasso")
  # The issue's reproduction: six groups in ten folds leave four folds empty,
  # whose zero deviances entered the CV mean and its standard error.
  expect_error(act_fit(form, poisson(), data = d, lambda = "cv", group = id, k = 10L,
                       nlambda = 5L), class = "zuactglm_error_data")
  expect_snapshot(act_fit(form, poisson(), data = d, lambda = "cv", group = id, k = 10L,
                          nlambda = 5L), error = TRUE)
  # Straddled over k: a fit runs exactly when every one of the k folds of the
  # six keys has rows, and its CV table then has k folds.
  for (k in 2:8) {
    full <- length(unique(act_folds(1:6, k))) == k
    call <- function() act_fit(form, poisson(), data = d, lambda = "cv", group = id,
                               k = k, nlambda = 5L)
    if (full) {
      expect_identical(ncol(call()$cv$fold), k)
    } else {
      expect_error(call(), class = "zuactglm_error_data")
      expect_snapshot(call(), error = TRUE)
    }
  }
  # A fold whose rows are all dropped (zero weight) has no kept rows either.
  folds <- act_folds(d$id, 2L)
  d$w <- ifelse(folds == 1L, 0, 1)
  expect_error(act_fit(form, poisson(), data = d, weights = w, lambda = "cv", group = id,
                       k = 2L, nlambda = 5L), class = "zuactglm_error_data")
  expect_snapshot(act_fit(form, poisson(), data = d, weights = w, lambda = "cv", group = id,
                          k = 2L, nlambda = 5L), error = TRUE)
})
