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
  withr::local_seed(9)
  n <- 300
  x <- rnorm(n)
  d <- data.frame(y = rtweedie_cpg(exp(0.3 + 0.4 * x), 1, 1.5), x = x)
  fit <- act_fit(y ~ t_linear(x), family = act_tweedie(NULL), data = d)
  grid <- seq(1.1, 1.9, by = 0.1)
  expect_equal(fit$tweedie$grid, grid)
  lls <- vapply(grid, function(p) {
    f <- act_fit(y ~ t_linear(x), family = act_tweedie(p), data = d)
    tweedie_ll(d$y, predict(f, d, type = "response"), p, k = 2L)
  }, numeric(1))
  expect_equal(fit$tweedie$power, grid[which.max(lls)])
  expect_equal(fit$tweedie$loglik, lls, tolerance = 1e-10)
  expect_equal(fit$family$power, fit$tweedie$power)
})

test_that("the Tweedie density has mass 1, mean mu and variance phi mu^p (#55)", {
  # The moments define the Tweedie distribution, so they check the density's
  # parametrisation without any series: P(0) plus the integral of the
  # density over y > 0 is 1, and the mean and variance are mu and phi mu^p.
  dens <- function(y, mu, phi, p) exp(zuactglm:::act_tweedie_logdens(y, mu, phi, p))
  int <- function(g) integrate(g, 0, 1, rel.tol = 1e-10, subdivisions = 1000L)$value +
    integrate(g, 1, Inf, rel.tol = 1e-10, subdivisions = 1000L)$value
  for (p in c(1.2, 1.5, 1.8)) for (mu in c(0.7, 3)) for (phi in c(0.5, 2)) {
    p0 <- dens(0, mu, phi, p)
    lab <- sprintf("p = %.1f, mu = %.1f, phi = %.1f", p, mu, phi)
    expect_equal(p0, exp(-mu^(2 - p) / (phi * (2 - p))), tolerance = 1e-14, label = lab)
    expect_equal(p0 + int(function(y) dens(y, mu, phi, p)), 1, tolerance = 1e-8, label = lab)
    expect_equal(int(function(y) y * dens(y, mu, phi, p)), mu, tolerance = 1e-8, label = lab)
    expect_equal(p0 * mu^2 + int(function(y) (y - mu)^2 * dens(y, mu, phi, p)), phi * mu^p,
                 tolerance = 1e-8, label = lab)
  }
})

test_that("the Tweedie log density equals the compound Poisson-gamma series (#55)", {
  withr::local_seed(551)
  # Amounts up to 5000, where the old series underflowed to -Inf, and powers
  # near both ends of (1, 2).
  y <- c(0, 1e-3, 0.5, 1, 3, 10, 100, 500, 5000, rexp(30, 0.05))
  mu <- runif(length(y), 0.5, 5)
  phi <- runif(length(y), 0.3, 3)
  for (p in c(1.1, 1.3, 1.5, 1.7, 1.9)) {
    # The reference sums every claim count up to four times the largest
    # term's, past which the terms are negligible.
    J <- ceiling(4 * max(y^(2 - p) / (phi * (2 - p)))) + 200L
    ld <- zuactglm:::act_tweedie_logdens(y, mu, phi, p)
    expect_true(all(is.finite(ld)))
    expect_equal(ld, tweedie_logdens_ref(y, mu, phi, p, J = J), tolerance = 1e-12,
                 label = sprintf("log density at p = %.1f", p))
  }
})

test_that("the Tweedie profile likelihood gives a weighted row the dispersion phi / w (#55)", {
  withr::local_seed(552)
  n <- 400L
  d <- data.frame(x = runif(n), w = runif(n, 0.5, 2))
  mu <- exp(0.5 + d$x)
  d$y <- rtweedie_cpg(mu, 2 / d$w, 1.5)
  fit <- act_fit(y ~ t_linear(x), family = act_tweedie(NULL), weights = w, data = d)
  lls <- vapply(fit$tweedie$grid, function(p) {
    f <- act_fit(y ~ t_linear(x), family = act_tweedie(p), weights = w, data = d)
    tweedie_ll(d$y, predict(f, d, type = "response"), p, k = 2L, w = d$w)
  }, numeric(1))
  expect_equal(fit$tweedie$loglik, lls, tolerance = 1e-10)
  expect_equal(fit$tweedie$power, fit$tweedie$grid[which.max(lls)])
})

test_that("act_tweedie(NULL) recovers the power the data were simulated at (#55)", {
  # The issue's reproduction: simulated at p = 1.5, the old profile chose 1.4.
  withr::local_seed(1)
  n <- 4000L
  x <- runif(n)
  d <- data.frame(y = rtweedie_cpg(exp(0.5 + x), 2, 1.5), x = x)
  fit <- act_fit(y ~ t_linear(x), family = act_tweedie(NULL), data = d)
  expect_equal(fit$tweedie$power, 1.5)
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

test_that("act_tweedie(NULL) profiles the power over the fit's kept rows (#69)", {
  withr::local_seed(69)
  n <- 500L
  d <- data.frame(x = runif(n), e = runif(n, 0.5, 1), w = runif(n, 0.5, 2))
  d$y <- rtweedie_cpg(d$e * exp(d$x), 1, 1.5)
  pos <- which(d$y > 0)
  d$e[pos[1]] <- NA # the issue's case: a positive claim with an NA exposure
  d$e[pos[2]] <- 0  # a zero exposure, offset -Inf
  d$w[pos[3]] <- 0  # a zero weight
  fit <- act_fit(y ~ t_linear(x), act_tweedie(NULL), data = d, offset = log(e), weights = w)
  expect_identical(fit$dropped, 3L)
  # Oracle: the same fit on the data without the dropped rows.
  ref <- act_fit(y ~ t_linear(x), act_tweedie(NULL), data = d[-pos[1:3], ],
                 offset = log(e), weights = w)
  expect_true(all(is.finite(fit$tweedie$loglik)))
  expect_identical(fit$tweedie, ref$tweedie)
  expect_identical(coef(fit), coef(ref))
})

test_that("a Tweedie profile with no finite log-likelihood is refused as such (#69)", {
  # Two rows and two coefficients: every grid fit is exact, so Pearson's
  # dispersion is 0 / 0 at every power.
  d <- data.frame(x = c(0, 1), y = c(1, 2))
  expect_error(act_fit(y ~ t_linear(x), act_tweedie(NULL), data = d),
               class = "zuactglm_error_data", regexp = "profile log-likelihood")
})

test_that("fit$deviance and act_path()$deviance are the model's deviance, the objective apart (#72)", {
  withr::local_seed(16)
  n <- 2000L
  d <- data.frame(f = factor(sample(letters[1:5], n, TRUE)), x = rnorm(n),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, d$exposure * exp(-1 + 0.2 * as.integer(d$f) + 0.1 * d$x))
  form <- y ~ t_nominal(f, penalty = "lasso") + t_linear(x, penalty = "ridge")
  # Oracle: the family's own deviance residuals at the fit's means, and the
  # objective written out from the stored penalty vectors (no map here, so
  # the solver's coordinates are the coefficients).
  dev_at <- function(fit, beta) {
    fit$coefficients[] <- beta
    mu <- predict(fit, d, type = "response") * d$exposure
    sum(poisson()$dev.resids(d$y, mu, rep(1, n)))
  }
  pen_at <- function(fit, beta) sum(fit$lasso * abs(beta)) + 0.5 * sum(fit$ridge * beta^2)
  fit <- act_fit(form, poisson(), data = d, offset = log(exposure), lambda = 0.05)
  expect_equal(fit$deviance, dev_at(fit, fit$coefficients), tolerance = 1e-12)
  expect_gt(pen_at(fit, fit$coefficients), 0)
  expect_equal(fit$objective, fit$deviance + 2 * pen_at(fit, fit$coefficients),
               tolerance = 1e-12)
  p <- act_fit(form, poisson(), data = d, offset = log(exposure), lambda = "path",
               nlambda = 6L)
  pth <- act_path(p)
  for (i in seq_along(pth$lambda)) {
    beta <- pth$coefficients[, i]
    lam_fit <- act_fit(form, poisson(), data = d, offset = log(exposure),
                       lambda = pth$lambda[i])
    expect_equal(pth$deviance[i], dev_at(p, beta), tolerance = 1e-12,
                 label = sprintf("path deviance at lambda %d", i))
    expect_equal(pth$objective[i], pth$deviance[i] + 2 * pen_at(lam_fit, beta),
                 tolerance = 1e-12, label = sprintf("path objective at lambda %d", i))
  }
  # An unpenalised fit's objective is its deviance.
  g <- act_fit(form, poisson(), data = d, offset = log(exposure))
  expect_identical(g$objective, g$deviance)
})

test_that("λ_max divides each gradient by its coordinate's full lasso multiplier, weight × w_j (#77)", {
  withr::local_seed(21)
  n <- 3000L
  d <- data.frame(f = factor(sample(letters[1:4], n, TRUE)), x = rnorm(n))
  d$y <- rpois(n, exp(-1 + 0.3 * as.integer(d$f) + 0.2 * d$x))
  # Independent oracle: the deviance gradient X'(y - mu) at glm()'s null fit,
  # over §6.4's weights from its working weights, times each term's weight.
  g0 <- glm(y ~ 1, family = poisson(), data = d)
  w0 <- weights(g0, type = "working")
  r0 <- d$y - fitted(g0)
  base <- names(which.max(table(d$f)))
  lev <- setdiff(levels(d$f), base)
  pi <- vapply(lev, function(l) sum(w0[d$f == l]) / sum(w0), 1)
  g_f <- vapply(lev, function(l) sum(r0[d$f == l]), 1)
  sd_x <- sqrt(sum(w0 * (d$x - sum(w0 * d$x) / sum(w0))^2) / sum(w0))
  g_x <- sum(d$x * r0)
  for (wt in list(c(1, 1), c(0.25, 1), c(4, 1), c(0.25, 4), c(4, 0.25))) {
    form <- y ~ t_nominal(f, penalty = "lasso", weight = wt[1]) +
      t_linear(x, penalty = "lasso", weight = wt[2])
    lab <- sprintf("weights %g and %g", wt[1], wt[2])
    p <- act_fit(form, poisson(), data = d, lambda = "path", nlambda = 5L)
    lam_max <- act_path(p)$lambda[1]
    hand <- max(abs(g_f) / (wt[1] * sqrt(pi * (1 - pi))), abs(g_x) / (wt[2] * sd_x))
    expect_equal(lam_max, hand, tolerance = 1e-8, label = lab)
    # At λ_max every penalised coefficient is zero, just below it one is not.
    expect_true(all(abs(act_path(p)$coefficients[-1, 1]) <= 1e-10), label = lab)
    below <- act_fit(form, poisson(), data = d, lambda = lam_max * 0.95)
    expect_true(any(abs(below$coefficients[-1]) > 1e-6), label = lab)
  }
  # A term weight of 0 leaves the term unpenalised, so λ_max is the other
  # term's, and a path whose lasso terms all have weight 0 is refused.
  p0 <- act_fit(y ~ t_nominal(f, penalty = "lasso", weight = 0) +
                  t_linear(x, penalty = "lasso"), poisson(), data = d,
                lambda = "path", nlambda = 3L)
  expect_equal(act_path(p0)$lambda[1], abs(g_x) / sd_x, tolerance = 1e-8)
  expect_error(act_fit(y ~ t_nominal(f, penalty = "lasso", weight = 0), poisson(), data = d,
                       lambda = "path", nlambda = 3L),
               class = "zuactglm_error_data")
})
