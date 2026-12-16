# Stage 5: act_refit() — unshrunk refit on the selected structure, with
# standard errors, equal to glm() on the collapsed design (D5).

test_that("refit coefficients and SEs equal glm() on the collapsed design", {
  set.seed(11)
  n <- 400
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  d <- data.frame(y = rpois(n, 1.5), f = f, x = rnorm(n), exposure = runif(n, 0.5, 1))
  fit <- act_fit(y ~ t_fused(f) + t_linear(x), family = poisson(),
                 offset = log(exposure), data = d, lambda = 10) # partial merge
  g <- act_groups(fit)[[1]]
  expect_gt(length(unique(g$group)), 1L)
  expect_lt(length(unique(g$group)), nlevels(d$f))
  r <- act_refit(fit)
  coll <- factor(g$group[match(as.character(d$f), g$level)], levels = sort(unique(g$group)))
  d2 <- d; d2$f <- coll
  gm <- if (nlevels(coll) > 1L)
    glm(y ~ f + x, family = poisson(), offset = log(exposure), data = d2)
  else glm(y ~ x, family = poisson(), offset = log(exposure), data = d2)
  expect_equal(unname(r$coefficients), unname(coef(gm)), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(summary(gm)$coefficients[, 2]), tolerance = 1e-5)
})

test_that("refit keeps surviving terms and drops zero ones", {
  set.seed(2027)
  n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1)) # x2 has no effect
  fit <- act_fit(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 30)
  expect_true(abs(fit$coefficients["x2"]) <= 1e-10)
  expect_true(abs(fit$coefficients["x1"]) > 1e-6)
  r <- act_refit(fit)
  expect_false("x2" %in% names(r$coefficients))
  expect_true("x1" %in% names(r$coefficients))
  gm <- glm(y ~ x1, family = poisson(), offset = log(exposure), data = d)
  expect_equal(unname(r$coefficients), unname(coef(gm)), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(summary(gm)$coefficients[, 2]), tolerance = 1e-5)
})

test_that("refit standard errors use the kept rows' offset when rows are dropped", {
  withr::local_seed(31)
  n <- 300L
  d <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE)),
                  off = rnorm(n, 0, 0.3), w = runif(n, 0.5, 2))
  d$y <- 2 + d$off + 0.5 * (d$a == "q") + rnorm(n)
  d$w[1:7] <- 0 # dropped rows: the dispersion is over the other 293
  fit <- act_fit(y ~ t_nominal(a), family = gaussian(), offset = off, weights = w,
                 data = d, lambda = 0)
  r <- expect_no_warning(act_refit(fit))
  kept <- d[-(1:7), ]
  kept$a <- relevel(kept$a, fit$structure[[1]]$base) # the fit's base level
  gm <- glm(y ~ a, family = gaussian(), offset = off, weights = w, data = kept)
  expect_equal(unname(r$se), unname(summary(gm)$coefficients[, 2]), tolerance = 1e-8)
})
