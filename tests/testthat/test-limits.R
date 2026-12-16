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

test_that("max_coef counts the coefficients left after empty levels are removed (#36)", {
  # Ten declared levels, two without rows: the intercept and seven levels.
  d <- data.frame(f = factor(rep(letters[1:8], length.out = 80L), levels = letters[1:10]),
                  y = seq_len(80L))
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 8))
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 9))
  expect_error(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 7),
               class = "zuactglm_error_size")
})
