# D12: every iteration limit that runs out is zuactglm_error_converge, never a
# fit returned as if it had converged. The outer IRLS limit is in
# test-fit-glm.R; the inner sweep limit, the line search and the null fit
# are here (#37).

test_that("an inner solve that runs out of sweeps is zuactglm_error_converge (#37)", {
  d <- fused_fixture()
  form <- y ~ t_fused(f) + t_linear(x, penalty = "lasso")
  expect_error(act_fit(form, family = poisson(), offset = log(exposure), data = d,
                       lambda = 0.5, inner_maxit = 1L),
               class = "zuactglm_error_converge")
  # Every route to the inner solver: the path, CV and an unpenalised
  # monotone fit, which is coordinate descent too.
  expect_error(act_fit(form, family = poisson(), offset = log(exposure), data = d,
                       lambda = "path", nlambda = 3L, inner_maxit = 1L),
               class = "zuactglm_error_converge")
  d$g <- rep(seq_len(40L), length.out = nrow(d))
  expect_error(act_fit(form, family = poisson(), offset = log(exposure), data = d,
                       lambda = "cv", group = g, k = 3L, nlambda = 3L, inner_maxit = 1L),
               class = "zuactglm_error_converge")
  expect_error(act_fit(y ~ t_fused(f, monotone = "increasing"), family = poisson(),
                       offset = log(exposure), data = d, inner_maxit = 1L),
               class = "zuactglm_error_converge")
  # The same problem with the default sweep limit converges to its optimum.
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 0.5)
  expect_kkt(fit)
})

test_that("the inner solver reports whether it met its tolerance and starts where asked (#37)", {
  withr::local_seed(37)
  X <- matrix(stats::rnorm(120), 30, 4)
  X[, 2] <- X[, 1] + 0.3 * X[, 2] # correlated columns: many sweeps
  H <- crossprod(X) + diag(4) * 0.1
  g <- c(3, -2, 1, 0.5)
  la <- c(0.5, 0.2, 0, 1); ri <- rep(0, 4); lo <- rep(-Inf, 4); hi <- rep(Inf, 4)
  inner <- function(maxit, start = NULL)
    .Call(zuactglm:::C_zag_inner, H, g, NULL, la, ri, lo, hi, maxit, 1e-13, start)
  one <- inner(1L)
  expect_false(one$converged)
  expect_identical(one$sweeps, 1L)
  full <- inner(10000L)
  expect_true(full$converged)
  expect_gt(full$sweeps, 1L)
  expect_lt(full$sweeps, 10000L)
  expect_equal(full$beta, inner_oracle(H, g, la, ri, lo, hi)$beta, tolerance = 1e-9)
  # The limit straddled at the sweeps the problem needs.
  need <- full$sweeps
  expect_false(inner(need - 1L)$converged)
  expect_true(inner(need)$converged)
  expect_identical(inner(need + 1L)$sweeps, need)
  expect_identical(inner(need + 1L)$beta, full$beta)
  # Started at its own solution, the first sweep moves nothing.
  warm <- inner(10000L, full$beta)
  expect_true(warm$converged)
  expect_identical(warm$sweeps, 1L)
  expect_equal(warm$beta, full$beta, tolerance = 1e-12)
  expect_error(inner(10L, c(0, NA, 0, 0)), class = "zuactglm_error_data")
  expect_error(inner(10L, c(0, 0)), class = "zuactglm_error_data")
})

test_that("a line search that finds no descent step is zuactglm_error_converge (#37)", {
  d <- fit_fixture(200L, 37L)
  # A family whose deviance rises along every IRLS step: the line search
  # can never lower it, so no step is a fit.
  fam <- stats::poisson()
  fam$dev.resids <- function(y, mu, wt) -stats::poisson()$dev.resids(y, mu, wt)
  expect_error(act_fit(y ~ t_nominal(a) + t_linear(x), family = fam,
                       offset = log(exposure), data = d),
               class = "zuactglm_error_converge")
})

test_that("an intercept-only null fit that does not converge is zuactglm_error_converge (#37)", {
  d <- fit_fixture(200L, 38L)
  # The §6.4 weights come from the null fit; with one IRLS step it cannot
  # converge from the family's starting values.
  expect_error(zuactglm:::act_null_fit(stats::poisson(), d$y, rep(1, nrow(d)),
                                       log(d$exposure), maxit = 1L),
               class = "zuactglm_error_converge")
  null <- zuactglm:::act_null_fit(stats::poisson(), d$y, rep(1, nrow(d)), log(d$exposure))
  # Converged: the intercept is the closed-form Poisson MLE.
  expect_equal(null$eta[1] - log(d$exposure[1]), log(sum(d$y) / sum(d$exposure)),
               tolerance = 1e-10)
})

test_that("an unpenalised fit on aliased columns is zuactglm_error_converge", {
  d <- fit_fixture(200L, 39L)
  d$x2 <- 2 * d$x
  # glm() finds the same design rank-deficient and aliases x2.
  g <- glm_tight(y ~ a + x + x2, family = poisson(), offset = log(exposure), data = d)
  expect_true(is.na(coef(g)[["x2"]]))
  expect_error(act_fit(y ~ t_nominal(a) + t_linear(x) + t_linear(x2), family = poisson(),
                       offset = log(exposure), data = d), class = "zuactglm_error_converge")
  expect_snapshot(act_fit(y ~ t_nominal(a) + t_linear(x) + t_linear(x2), family = poisson(),
                          offset = log(exposure), data = d), error = TRUE)
  # A ridge penalty makes the same system positive definite.
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x, penalty = "ridge") +
                   t_linear(x2, penalty = "ridge"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 1)
  expect_kkt(fit)
})

test_that("a zero diagonal takes the projection of 0, a NaN is never converged (#66)", {
  inner <- function(H, g, lo = c(-Inf, -Inf), hi = c(Inf, Inf), la = c(0, 0))
    .Call(zuactglm:::C_zag_inner, H, g, NULL, la, c(0, 0), lo, hi, 100L, 1e-12, NULL)
  H <- matrix(c(2, 0, 0, 0), 2)
  # The issue's reproduction: the second column is all zero, so its
  # coordinate is flat; it was 0 / 0 = NaN, reported as converged.
  for (box in list(list(c(-Inf, -Inf), c(Inf, Inf), 0), list(c(-Inf, 0), c(Inf, 0), 0),
                   list(c(-Inf, 0.5), c(Inf, 2), 0.5), list(c(-Inf, -2), c(Inf, -0.5), -0.5))) {
    for (la in list(c(0, 0), c(0, 0.3))) {
      r <- inner(H, c(1, 0), box[[1]], box[[2]], la)
      expect_true(r$converged)
      expect_identical(r$beta, c(0.5, box[[3]]))
      expect_identical(r$kkt, 0)
    }
  }
  # A NaN in the gradient or the Hessian is a non-finite coefficient, never
  # converged.
  r <- inner(diag(2), c(1, NaN))
  expect_false(r$converged)
  expect_true(is.nan(r$kkt))
  r <- inner(matrix(c(2, 0, 0, NaN), 2), c(1, 1))
  expect_false(r$converged)
})

test_that("a CV fold whose training rows have an all-zero linear column pins it at 0 (#66)", {
  # The issue's reproduction: a 0/1 flag whose ones are all in one policy,
  # so one fold's training rows have none. It failed with a base error. Here
  # the policy has 40 rows, so that its flag is estimable where it is seen.
  withr::local_seed(3)
  n <- 1500L
  d <- data.frame(id = sample(1:300, n, TRUE), x = rnorm(n),
                  f = factor(sample(letters[1:4], n, TRUE)), exposure = runif(n, 0.2, 1))
  d$id[1:40] <- 1L
  d$flag <- as.numeric(d$id == 1L)
  d$y <- rpois(n, d$exposure * exp(-1 + 0.3 * d$x + 0.5 * d$flag))
  form <- y ~ t_linear(x) + t_linear(flag) + t_nominal(f, penalty = "lasso")
  k <- 5L; nlam <- 6L
  fit <- act_fit(form, poisson(), data = d, offset = log(exposure), lambda = "cv",
                 group = id, k = k, nlambda = nlam)
  folds <- act_folds(d$id, k)
  without <- unique(folds[d$flag == 1])
  expect_length(without, 1L)
  # Oracle: per-fold fits on the training rows with the full data's §6.4
  # weights and base, the flag's term left out where the training rows have
  # no flag, and its validation rows scored with the flag at 0.
  grid <- fit$path$lambda
  env <- environment()
  flag_col <- match("flag", names(fit$coefficients))
  fold_dev <- unname(as.matrix(fit$cv$fold))
  base <- fit$structure[[3]]$base
  for (f in seq_len(k)) {
    tr <- which(folds != f); va <- which(folds == f)
    drop <- f == without
    fm <- if (drop) y ~ t_linear(x) + t_nominal(f, penalty = "lasso", base = base)
          else y ~ t_linear(x) + t_linear(flag) + t_nominal(f, penalty = "lasso", base = base)
    uw <- if (drop) fit$scale_weights[-flag_col] else fit$scale_weights
    terms <- zuactglm:::act_parse_terms(fm, env)
    for (i in seq_len(nlam)) {
      ff <- zuactglm:::act_engine(terms, poisson(), d$y[tr], d[tr, ], log(d$exposure[tr]),
                                   rep(1, length(tr)), env, lambda = grid[i],
                                   max_coef = 4000, maxit = 50, tol = 1e-12,
                                   inner_maxit = 100000L, inner_tol = 1e-12,
                                   unit_w_override = uw)
      mu <- predict(ff, d[va, ], type = "response") * d$exposure[va]
      expect_equal(fold_dev[i, f],
                   sum(poisson()$dev.resids(d$y[va], mu, rep(1, length(va)))),
                   tolerance = 1e-8, label = sprintf("fold %d, lambda %d", f, i))
    }
  }
})

test_that("a column that is zero on every kept row of the fit is refused as data (#66)", {
  withr::local_seed(66)
  n <- 200L
  d <- data.frame(x = rnorm(n), z = 0, f = factor(sample(letters[1:3], n, TRUE)),
                  w = rep(c(0, 1), c(20L, n - 20L)))
  d$y <- rpois(n, exp(0.2 * d$x))
  # An unpenalised term, through Cholesky and through coordinate descent
  # (beside a lasso term), and a penalised one.
  for (form in list(y ~ t_linear(x) + t_linear(z),
                    y ~ t_linear(x) + t_linear(z) + t_nominal(f, penalty = "lasso"),
                    y ~ t_linear(x) + t_linear(z, penalty = "ridge"))) {
    expect_error(act_fit(form, poisson(), data = d, lambda = 0.1),
                 class = "zuactglm_error_data")
  }
  # Zero only on the rows the fit drops: the column has kept rows.
  d$z[1:20] <- 1
  expect_error(act_fit(y ~ t_linear(x) + t_linear(z), poisson(), data = d, weights = w),
               class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_linear(x) + t_linear(z), poisson(), data = d, weights = w),
                  error = TRUE)
  d$z[21] <- 1
  fit <- act_fit(y ~ t_linear(x) + t_linear(z), poisson(), data = d, weights = w)
  g <- glm_tight(y ~ x + z, poisson(), data = d, weights = w)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-8)
  # A spline whose knots leave a span with no value has an all-zero basis
  # column; unpenalised it was a singular Hessian.
  # Its second basis column lives on [-4, -3.6], where no value lies; the
  # first, also there, is the one dropped (D18).
  kn <- c(rep(-4, 4), -3.8, -3.6, 0, rep(4, 4))
  expect_true(all(d$x > -3.6 & d$x < 4))
  expect_error(act_fit(y ~ t_spline(x, df = 7, knots = kn, penalty = "none"), poisson(),
                       data = d), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_spline(x, df = 7, knots = kn, penalty = "none"), poisson(),
                          data = d), error = TRUE)
})

test_that("a step to an invalid mean or a non-finite deviance is halved, as glm() halves it (#66)", {
  withr::local_seed(1)
  n <- 300L
  x <- runif(n, -1, 1)
  # A log-link binomial whose IRLS steps leave (0, 1) on the way: glm()
  # halves them and converges inside the domain, and so must the fit, to
  # glm()'s coefficients. It failed with a base error. The log link is not
  # canonical, so the oracle is glm_tight() (#123).
  d <- data.frame(x = x, y = rbinom(n, 1, exp(-0.15 + 0.12 * x)))
  seen <- character(0)
  g <- withCallingHandlers(
    glm_tight(y ~ x, binomial(link = "log"), data = d, start = c(-0.5, 0)),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("step size truncated", seen)))
  expect_true(g$converged && !g$boundary)
  fit <- act_fit(y ~ t_linear(x), binomial(link = "log"), data = d, start = c(-0.5, 0),
                 maxit = 100)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-10)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-10)
  # An identity-link Poisson whose counts are 0 at x = -1: from the family's
  # starting values the first step leaves the domain, and no halving towards
  # the zero coefficients returns to it. glm() stops, and the fit is
  # zuactglm_error_converge (D12); it failed with a base error.
  d0 <- data.frame(x = rep(c(-1, 0, 1), each = 50L),
                   y = c(rep(0, 50L), rpois(50L, 0.5), rpois(50L, 3)))
  expect_error(suppressWarnings(glm(y ~ x, poisson(link = "identity"), data = d0)), "valid")
  expect_error(act_fit(y ~ t_linear(x), poisson(link = "identity"), data = d0),
               class = "zuactglm_error_converge")
  expect_snapshot(act_fit(y ~ t_linear(x), poisson(link = "identity"), data = d0), error = TRUE)
})

test_that("rescaling correlated lasso covariates converges to the same fit (#103)", {
  withr::local_seed(1)
  n <- 2000L
  z <- stats::rnorm(n)
  x1 <- z + 0.05 * stats::rnorm(n)
  x2 <- z + 0.05 * stats::rnorm(n) # correlation about 0.998 with x1
  expo <- stats::runif(n, 0.2, 1)
  y <- stats::rpois(n, expo * exp(-2 + 0.3 * x1 + 0.2 * x2))
  lambda <- 0.02
  # The oracle: Newton's method on the penalised score equations of the
  # active set, X'(mu - y) + lambda u sign(c) = 0 with the fit's signs, the
  # Hessian equilibrated by its column norms, iterated until a step moves no
  # coefficient by 1e-15 relative.
  newton <- function(X, off, m, b) {
    sgn <- sign(b) * (m > 0)
    D <- 1 / sqrt(colSums(X^2))
    for (i in 1:100) {
      mu <- exp(drop(X %*% b) + off)
      g <- drop(crossprod(X, mu - y)) + m * sgn
      H <- crossprod(X, X * mu)
      st <- D * solve(D * t(D * H), D * g)
      b <- b - st
      if (max(abs(st) / pmax(abs(b), 1e-300)) < 1e-15) break
    }
    b
  }
  # Each fit goes through the automatic KKT check, whose stored residual is
  # measured relative to the column's scale (#129).
  for (s in c(1e-7, 1, 1e2, 1e4)) {
    d <- data.frame(y = y, x1 = x1 * s, x2 = x2 * s, expo = expo)
    fit <- act_fit(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso"),
                   poisson(), offset = log(expo), data = d, lambda = lambda)
    b <- unname(fit$coefficients)
    expect_true(all(b != 0), label = sprintf("both covariates active at s = %g", s))
    X <- cbind(1, d$x1, d$x2)
    m <- lambda * c(0, unname(fit$scale_weights)[-1L])
    b_ref <- newton(X, log(expo), m, b)
    expect_lte(max(abs(b - b_ref) / abs(b_ref)), 1e-8,
               label = sprintf("max relative difference from Newton at s = %g", s))
  }
})
