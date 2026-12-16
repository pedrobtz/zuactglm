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
  # Recompute the per-fold deviances independently from per-fold fits. The
  # §6.4 weights are computed once on the full data and held fixed across
  # folds, so the per-fold fits here reuse the full fit's scale weights.
  folds <- act_folds(d$g, k)
  grid <- fit$path$lambda
  terms <- zuactglm:::act_parse_terms(form, environment())
  dev_mat <- matrix(0, nlam, k)
  for (f in seq_len(k)) {
    tr <- which(folds != f); va <- which(folds == f)
    for (i in seq_len(nlam)) {
      ff <- zuactglm:::act_engine(terms, poisson(), d$y[tr], d[tr, ],
                                   log(d$exposure[tr]), rep(1, length(tr)),
                                   environment(), lambda = grid[i], max_coef = 4000,
                                   maxit = 50, tol = 1e-12, inner_maxit = 1000L,
                                   inner_tol = 1e-12, unit_w_override = fit$scale_weights)
      eta_va <- stats::predict(ff, d[va, ], type = "link") + log(d$exposure[va])
      dev_mat[i, f] <- sum(poisson()$dev.resids(d$y[va], exp(eta_va), rep(1, length(va))))
    }
  }
  expect_equal(unname(cv$deviance), unname(rowMeans(dev_mat)), tolerance = 1e-6)
  expect_equal(unname(as.matrix(cv$fold)), unname(dev_mat), tolerance = 1e-6)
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
                       nlambda = 5L),
               class = "zuactglm_error_data", regexp = "no rows")
  # Straddled over k: a fit runs exactly when every one of the k folds of the
  # six keys has rows, and its CV table then has k folds.
  for (k in 2:8) {
    full <- length(unique(act_folds(1:6, k))) == k
    call <- function() act_fit(form, poisson(), data = d, lambda = "cv", group = id,
                               k = k, nlambda = 5L)
    if (full) {
      expect_identical(ncol(call()$cv$fold), k)
    } else {
      expect_error(call(), class = "zuactglm_error_data", regexp = "no rows")
    }
  }
  # A fold whose rows are all dropped (zero weight) has no kept rows either.
  folds <- act_folds(d$id, 2L)
  d$w <- ifelse(folds == 1L, 0, 1)
  expect_error(act_fit(form, poisson(), data = d, weights = w, lambda = "cv", group = id,
                       k = 2L, nlambda = 5L),
               class = "zuactglm_error_data", regexp = "no rows")
})
