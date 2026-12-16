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
  g <- glm(y ~ a + x + x2, family = poisson(), offset = log(exposure), data = d)
  expect_true(is.na(coef(g)[["x2"]]))
  expect_error(act_fit(y ~ t_nominal(a) + t_linear(x) + t_linear(x2), family = poisson(),
                       offset = log(exposure), data = d),
               "not positive definite", class = "zuactglm_error_converge")
  # A ridge penalty makes the same system positive definite.
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x, penalty = "ridge") +
                   t_linear(x2, penalty = "ridge"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 1)
  expect_kkt(fit)
})
