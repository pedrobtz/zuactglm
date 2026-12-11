test_that("max_coef is straddled: max_coef - 1 and max_coef fit, max_coef + 1 refuses", {
  # A factor with L levels contributes L - 1 columns plus the intercept.
  mk <- function(levels) {
    data.frame(f = factor(rep(seq_len(levels), length.out = 4L * levels)),
               y = seq_len(4L * levels))
  }
  k <- function(levels) levels # intercept + (levels - 1)
  d <- mk(10L) # k = 10
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 10))
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 11))
  expect_error(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 9),
               class = "zuactglm_error_size")
})
