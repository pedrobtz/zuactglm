test_that("unpenalised fits match stats::glm on four families", {
  d <- fit_fixture()
  d$z <- rgamma(nrow(d), 2, 2)
  d$succ <- rbinom(nrow(d), 20, 0.2)

  f_pois <- act_fit(y ~ t_nominal(a) + t_nominal(b) + t_linear(x) + t_inter(a, b),
                    family = poisson(), offset = log(exposure), data = d)
  g_pois <- glm(y ~ a + b + x + a:b, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f_pois$deviance, g_pois$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_pois, d)), unname(g_pois$linear.predictors) - log(d$exposure), tolerance = 1e-8)

  f_gam <- act_fit(z ~ t_nominal(a) + t_linear(x), family = Gamma(), weights = exposure, data = d)
  g_gam <- glm(z ~ a + x, family = Gamma(), weights = exposure, data = d)
  expect_equal(f_gam$deviance, g_gam$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_gam, d)), unname(g_gam$linear.predictors), tolerance = 1e-8)

  f_gau <- act_fit(y ~ t_nominal(a) + t_nominal(b) + t_linear(x), family = gaussian(), data = d)
  g_gau <- glm(y ~ a + b + x, family = gaussian(), data = d)
  expect_equal(f_gau$deviance, g_gau$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_gau, d)), unname(g_gau$linear.predictors), tolerance = 1e-8)

  f_bin <- act_fit(cbind(succ, 20 - succ) ~ t_nominal(a) + t_linear(x), family = binomial(), data = d)
  g_bin <- glm(cbind(succ, 20 - succ) ~ a + x, family = binomial(), data = d)
  expect_equal(f_bin$deviance, g_bin$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_bin, d)), unname(g_bin$linear.predictors), tolerance = 1e-8)
})

test_that("zero-exposure and zero-weight rows are dropped and counted", {
  d <- fit_fixture(200L, 7L)
  d$exposure[c(1, 2)] <- 0
  w <- rep(1, nrow(d)); w[3] <- 0
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                 offset = log(exposure), weights = w, data = d)
  expect_equal(fit$dropped, 3L)
  kept <- d[-c(1, 2, 3), ]
  g <- glm(y ~ a + x, family = poisson(), offset = log(exposure),
           weights = rep(1, nrow(kept)), data = kept)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
})

test_that("the base level is the most-exposed one unless base = says otherwise", {
  d <- fit_fixture(300L, 11L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = gaussian(), data = d)
  base <- fit$structure[[1]]$base
  expect_equal(base, names(which.max(tapply(rep(1, nrow(d)), d$a, sum))))
  # Same span as glm after releveling to that base.
  g <- glm(y ~ relevel(a, base) + x, family = gaussian(), data = d)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  fit2 <- act_fit(y ~ t_nominal(a, base = "c") + t_linear(x), family = gaussian(), data = d)
  expect_equal(fit2$structure[[1]]$base, "c")
  g2 <- glm(y ~ relevel(a, "c") + x, family = gaussian(), data = d)
  expect_equal(unname(predict(fit2, d)), unname(g2$linear.predictors), tolerance = 1e-8)
})

test_that("a separable binomial with maxit = 2 is zuactglm_error_converge", {
  d <- data.frame(x = c(0, 0, 1, 1), y = c(0, 0, 1, 1))
  expect_error(
    act_fit(y ~ t_linear(x), family = binomial(), data = d, maxit = 2),
    class = "zuactglm_error_converge"
  )
})

test_that("a bad formula or response is zuactglm_error_data", {
  d <- fit_fixture(50L, 3L)
  expect_error(act_fit(y ~ x, data = d), class = "zuactglm_error_data")
  d2 <- d; d2$y[1] <- NA
  expect_error(act_fit(y ~ t_linear(x), data = d2), class = "zuactglm_error_data")
})

test_that("an integer linear column fits as its double (#34)", {
  withr::local_seed(34)
  n <- 300L
  d <- data.frame(xi = sample(50:150, n, TRUE), a = factor(sample(letters[1:3], n, TRUE)),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, d$exposure * exp(-3 + 0.01 * d$xi))
  d$xd <- as.double(d$xi)
  f_int <- act_fit(y ~ t_nominal(a) + t_linear(xi), family = poisson(),
                   offset = log(exposure), data = d)
  g <- glm(y ~ a + xi, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f_int$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(f_int$coefficients[["xi"]]), unname(coef(g)[["xi"]]), tolerance = 1e-8)
  # Penalised, and through predict(): the same fit as the double column.
  f_i <- act_fit(y ~ t_nominal(a) + t_linear(xi, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 0.5)
  f_d <- act_fit(y ~ t_nominal(a) + t_linear(xd, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 0.5)
  expect_identical(unname(f_i$coefficients), unname(f_d$coefficients))
  expect_identical(predict(f_i, d), predict(f_d, d))
})

test_that("a cbind() binomial response multiplies the prior weights by its trials (#59)", {
  # The issue's reproduction, plus rows with no trials, which glm() gives
  # weight 0 and the fit drops and counts.
  withr::local_seed(6)
  n <- 500L
  x <- rnorm(n)
  m <- rpois(n, 5) + 1
  s <- rbinom(n, m, plogis(-0.5 + 0.7 * x))
  d <- data.frame(s, fl = m - s, x, pw = runif(n, 0.5, 2))
  d$s[1:3] <- 0
  d$fl[1:3] <- 0
  ctl <- glm.control(epsilon = 1e-14, maxit = 100)
  # glm() warns of nothing here: the counts are integers.
  f_w <- expect_no_warning(act_fit(cbind(s, fl) ~ t_linear(x), family = binomial(),
                                   data = d, weights = pw))
  g_w <- glm(cbind(s, fl) ~ x, family = binomial(), data = d, weights = pw, control = ctl)
  f_1 <- expect_no_warning(act_fit(cbind(s, fl) ~ t_linear(x), family = binomial(), data = d))
  g_1 <- glm(cbind(s, fl) ~ x, family = binomial(), data = d, control = ctl)
  for (cs in list(list(f_w, g_w), list(f_1, g_1))) {
    expect_equal(unname(coef(cs[[1]])), unname(coef(cs[[2]])), tolerance = 1e-8)
    expect_equal(cs[[1]]$deviance, cs[[2]]$deviance, tolerance = 1e-8)
    expect_identical(cs[[1]]$dropped, 3L)
    expect_equal(cs[[1]]$weight_sum, sum(cs[[2]]$prior.weights), tolerance = 1e-12)
  }
  # quasibinomial() reads the response the same way.
  f_q <- act_fit(cbind(s, fl) ~ t_linear(x), family = quasibinomial(), data = d, weights = pw)
  expect_equal(unname(coef(f_q)), unname(coef(g_w)), tolerance = 1e-8)
  # A proportion with fractional weights gets glm()'s warnings, once each,
  # whatever the engine's own starts, and a path of cold starts adds none.
  warnings_of <- function(expr) {
    seen <- character(0)
    withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    seen
  }
  d$prop <- d$s / m
  ref <- warnings_of(glm(prop ~ x, family = binomial(), data = d, weights = pw))
  expect_length(ref, 1L)
  expect_identical(warnings_of(act_fit(prop ~ t_linear(x), family = binomial(), data = d,
                                       weights = pw)), ref)
  expect_identical(warnings_of(act_fit(prop ~ t_linear(x, penalty = "lasso"),
                                       family = binomial(), data = d, weights = pw,
                                       lambda = "path", nlambda = 3L)), ref)
})
