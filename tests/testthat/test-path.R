# Stage 5: λ path, λ_max, and Tweedie power by profile likelihood.

test_that("λ_max zeroes every penalised coefficient, just below it does not", {
  d <- path_fixture()
  form <- y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
    t_linear(x3, penalty = "lasso")
  p <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
               lambda = "path", nlambda = 10)
  pth <- act_path(p)
  lam_max <- max(pth$lambda)
  expect_equal(lam_max, pth$lambda[1])
  # Independent oracle for λ_max = max |g_j| / w_j at the null fit: g is the
  # deviance gradient X'(y - mu_null), w the null-fit weighted sd.
  g0 <- glm(y ~ 1, family = poisson(), offset = log(exposure), data = d)
  w0 <- weights(g0, type = "working")
  X <- cbind(d$x1, d$x2, d$x3)
  g <- as.vector(crossprod(X, d$y - fitted(g0)))
  sd_x <- apply(X, 2L, function(v) {
    m <- sum(w0 * v) / sum(w0); sqrt(sum(w0 * (v - m)^2) / sum(w0))
  })
  expect_equal(lam_max, max(abs(g) / sd_x), tolerance = 1e-8)
  # Behavioural: clearly above λ_max every penalised coefficient is zero,
  # just below it one is not. (Exactly at the boundary the line search needs
  # a little margin, so the checks use 5 % around λ_max.)
  above <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                   lambda = lam_max * 1.05)
  expect_true(all(abs(above$coefficients[-1]) <= 1e-8),
              label = "all penalised coefficients zero above λ_max")
  just_below <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                        lambda = lam_max * 0.95)
  expect_true(any(abs(just_below$coefficients[-1]) > 1e-6),
              label = "one coefficient nonzero just below λ_max")
})

test_that("act_path returns the stored path", {
  d <- path_fixture(200L)
  p <- act_fit(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2),
               family = poisson(), offset = log(exposure), data = d,
               lambda = "path", nlambda = 7)
  pth <- act_path(p)
  expect_s3_class(pth, "act_path")
  expect_length(pth$lambda, 7L)
  expect_equal(ncol(pth$coefficients), 7L)
  expect_equal(nrow(pth$coefficients), length(p$coefficients))
  expect_error(act_path(act_fit(y ~ t_linear(x2), family = poisson(),
                               offset = log(exposure), data = d)),
               class = "zuactglm_error_data")
})

test_that("Tweedie power = NULL picks the grid's profile-likelihood maximum", {
  set.seed(9)
  n <- 300
  x <- rnorm(n)
  p0 <- 1.5
  mu0 <- exp(0.3 + 0.4 * x)
  lam0 <- mu0^(2 - p0) / (2 - p0)
  y <- vapply(lam0, function(l) sum(rgamma(rpois(1, l), shape = 1 / (2 - p0), scale = 2 - p0)),
              numeric(1))
  d <- data.frame(y = y, x = x)
  fit <- act_fit(y ~ t_linear(x), family = act_tweedie(NULL), data = d)
  grid <- seq(1.1, 1.9, by = 0.1)
  expect_equal(fit$tweedie$grid, grid)
  lls <- vapply(grid, function(p) {
    f <- act_fit(y ~ t_linear(x), family = act_tweedie(p), data = d)
    tweedie_ll(y, predict(f, d, type = "response"), p)
  }, numeric(1))
  expect_equal(fit$tweedie$power, grid[which.max(lls)])
  expect_equal(fit$tweedie$loglik, lls, tolerance = 1e-6)
  expect_equal(fit$family$power, fit$tweedie$power)
})

test_that("a fused term is fused at every λ of the path and in CV (#35)", {
  withr::local_seed(35)
  n <- 1500L
  d <- data.frame(f = factor(sample(letters[1:6], n, TRUE), ordered = TRUE),
                  g = sample(300L, n, TRUE), exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, d$exposure * exp(0.3 * pmin(as.integer(d$f), 4L)))
  for (mono in c("none", "increasing")) {
    form <- y ~ t_fused(f, monotone = mono)
    p <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "path", nlambda = 8)
    pth <- act_path(p)
    # Oracle: the single-λ fit, which split-codes the term (D13), at each λ.
    for (i in c(3L, 5L, 7L)) {
      one <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                     lambda = pth$lambda[i])
      expect_equal(unname(pth$coefficients[, i]), unname(one$coefficients),
                   tolerance = 1e-6, label = sprintf("path column %d, monotone %s", i, mono))
    }
    cv <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                  lambda = "cv", group = g, k = 3L, nlambda = 8)
    one <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                   lambda = cv$lambda)
    expect_equal(unname(cv$coefficients), unname(one$coefficients), tolerance = 1e-6)
  }
})

test_that("λ_max of a fused term is taken in the δ basis (#35)", {
  withr::local_seed(36)
  n <- 1500L
  d <- data.frame(f = factor(sample(letters[1:5], n, TRUE), ordered = TRUE),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, d$exposure * exp(c(0.6, 0.6, 0.2, 0, 0)[as.integer(d$f)]))
  for (mono in c("none", "decreasing")) {
    form <- y ~ t_fused(f, base = "a", monotone = mono)
    p <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "path", nlambda = 6)
    lam_max <- act_path(p)$lambda[1]
    # Independent oracle: with base a, δ_j = β_j - β_(j-1), so the gradient
    # in δ is the tail sum of the level gradients X'(y - mu_null).
    g0 <- glm(y ~ 1, family = poisson(), offset = log(exposure), data = d)
    g_lev <- vapply(letters[2:5], function(l) sum((d$y - fitted(g0))[d$f == l]), 1)
    g_delta <- rev(cumsum(rev(g_lev)))
    w <- p$scale_weights[-1]
    expect_equal(lam_max, max(abs(g_delta) / w), tolerance = 1e-8)
    expect_true(all(abs(act_path(p)$coefficients[-1, 1]) <= 1e-8),
                label = sprintf("every level at the base at λ_max, monotone %s", mono))
  }
})

test_that("the Tweedie profile fits get the call's threads and batch_size (#51)", {
  withr::local_options(zuactglm.batch_size = 1500L)
  withr::local_seed(51)
  n <- 300
  d <- data.frame(x = rnorm(n), g = factor(sample(letters[1:4], n, TRUE)))
  d$y <- ifelse(runif(n) < 0.5, 0, rgamma(n, 2, 1))
  engine <- zuactglm:::act_engine
  seen <- list()
  testthat::local_mocked_bindings(act_engine = function(...) {
    a <- list(...)
    seen[[length(seen) + 1L]] <<- a[c("threads", "batch_size")]
    engine(...)
  })
  fit <- act_fit(y ~ t_linear(x) + t_nominal(g), act_tweedie(NULL), data = d,
                 threads = 2L)
  # Seven grid fits and the final fit all get the same values.
  expect_length(seen, length(fit$tweedie$grid) + 1L)
  for (s in seen) {
    expect_identical(s$threads, 2L)
    expect_identical(s$batch_size, 1500L)
  }
})

test_that("a Tweedie profile fit is identical at threads = 2 and threads = 1 (#51)", {
  withr::local_seed(52)
  n <- 3000
  d <- data.frame(x = rnorm(n), g = factor(sample(letters[1:4], n, TRUE)))
  d$y <- ifelse(runif(n) < 0.5, 0, rgamma(n, 2, 1))
  f1 <- act_fit(y ~ t_linear(x) + t_nominal(g), act_tweedie(NULL), data = d, threads = 1L)
  f2 <- act_fit(y ~ t_linear(x) + t_nominal(g), act_tweedie(NULL), data = d, threads = 2L)
  expect_identical(f2$coefficients, f1$coefficients)
  expect_identical(f2$tweedie, f1$tweedie)
})
