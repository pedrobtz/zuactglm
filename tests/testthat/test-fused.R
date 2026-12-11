# Stage 4: t_fused() split coding, monotone bounds and act_groups().

test_that("split coding with penalty off matches glm() on the factor", {
  d <- fused_fixture()
  f <- act_fit(y ~ t_fused(f) + t_linear(x), family = poisson(),
               offset = log(exposure), data = d)
  g <- glm(y ~ f + x, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f, d)),
               unname(g$linear.predictors) - log(d$exposure), tolerance = 1e-8)
})

test_that("monotone fused: relativities are monotone, KKT holds, ties reported", {
  d <- fused_fixture()
  # Noise-only factor: with a lasso the monotone fit ties adjacent levels.
  d$y <- rpois(nrow(d), 1.5)
  f <- act_fit(y ~ t_fused(f, monotone = "increasing"), family = poisson(),
               offset = log(exposure), data = d, lambda = 0.5)
  lev <- setdiff(levels(d$f), f$structure[[1]]$base)
  coefs <- c(0, f$coefficients[paste0("f ", lev)])
  expect_true(all(diff(coefs) >= -1e-10), label = "relativities non-decreasing")
  expect_kkt(f)
  g <- act_groups(f)
  expect_length(g, 1L)
  tab <- g[[1]]
  expect_true(any(tab$type == "constraint"), label = "a constraint tie is reported")
  # A tied pair shares a group.
  tied <- tab$type[-1] == "constraint"
  expect_true(all(tab$group[-1][tied] == tab$group[-nrow(tab)][tied]),
              label = "tied levels share a group")
})

test_that("lasso merges are shown apart from constraint ties", {
  d <- fused_fixture()
  d$y <- rpois(nrow(d), 1.5) # no real level effect: large lambda fuses levels
  f <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure),
               data = d, lambda = 5)
  g <- act_groups(f)[[1]]
  expect_true(any(g$type == "lasso"), label = "lasso merges happened")
  expect_false(any(g$type == "constraint"), label = "no monotone bound, so no constraint ties")
  expect_lt(length(unique(g$group)), nrow(g), label = "at least two levels merged")
  expect_kkt(f)
})

test_that("decreasing monotone bounds the other way", {
  d <- fused_fixture()
  d$y <- rpois(nrow(d), 1.5)
  f <- act_fit(y ~ t_fused(f, monotone = "decreasing"), family = poisson(),
               offset = log(exposure), data = d, lambda = 0.5)
  lev <- setdiff(levels(d$f), f$structure[[1]]$base)
  coefs <- c(0, f$coefficients[paste0("f ", lev)])
  expect_true(all(diff(coefs) <= 1e-10), label = "relativities non-increasing")
  expect_kkt(f)
})
