test_that("a missing factor value becomes a (missing) level", {
  d <- fit_fixture(200L, 5L)
  d$a[c(1, 5)] <- NA
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = gaussian(), data = d)
  expect_true("(missing)" %in% fit$structure[[1]]$levels)
  expect_equal(fit$dropped, 0L)
  # Equal to glm with the level made explicit.
  d2 <- d; d2$a <- addNA(d2$a)
  g <- glm(y ~ a + x, family = gaussian(), data = d2)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
})

test_that("a numeric NA is an error without na = \"level\"", {
  d <- fit_fixture(100L, 6L)
  d$x[1] <- NA
  expect_error(act_fit(y ~ t_linear(x), data = d),
               class = "zuactglm_error_data")
  fit <- act_fit(y ~ t_linear(x, na = "level"), data = d)
  expect_equal(length(coef(fit)), 3L) # intercept, x, x(missing)
  expect_equal(fit$dropped, 0L)
})
