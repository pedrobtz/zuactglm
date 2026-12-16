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

test_that("act_lift()'s g is straddled at 2 and at nrow(data) (Stage 9)", {
  d <- pricing_fixture(n = 60L)
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  n <- nrow(d)
  expect_error(act_lift(fit, d, g = 1L), class = "zuactglm_error_data")
  expect_error(act_lift(fit, d, g = n + 1L), class = "zuactglm_error_data")
  # Each accepted g cuts the rows into g groups of floor or ceiling n / g,
  # and the groups' observed counts add up to the data's.
  for (g in c(2L, 3L, n - 1L, n)) {
    L <- act_lift(fit, d, g = g)$lift
    expect_identical(nrow(L), g)
    expect_true(all(L$n %in% c(n %/% g, -(-n %/% g))))
    expect_identical(sum(L$n), n)
    expect_equal(sum(L$observed), sum(d$y))
  }
})

test_that("act_folds()'s k is straddled at 2 (Stage 9)", {
  g <- sprintf("pol%03d", 1:40)
  expect_error(act_folds(g, k = 1L), class = "zuactglm_error_data")
  for (k in 2:3) {
    f <- act_folds(g, k = k)
    expect_true(all(f %in% seq_len(k)))
    expect_identical(sort(unique(f)), seq_len(k))
  }
})

test_that("t_spline()'s df is straddled at 4 (Stage 9)", {
  d <- data.frame(x = seq(0, 1, length.out = 80))
  d$y <- 1 + sin(4 * d$x)
  expect_error(t_spline(x, df = 3), class = "zuactglm_error_data")
  k <- vapply(4:5, function(df) {
    fit <- act_fit(y ~ t_spline(x, df = df, penalty = "none"), family = gaussian(), data = d)
    length(fit$coefficients)
  }, integer(1))
  # One coefficient per basis column the intercept leaves.
  expect_identical(diff(k), 1L)
})

test_that("max_coef alone refuses, at any thread count (#49)", {
  d <- data.frame(f = factor(rep(1:10, length.out = 40L)), y = 1:40)
  for (th in c(1L, 3L)) {
    run <- function(m) act_fit(y ~ t_nominal(f), family = gaussian(), data = d,
                               max_coef = m, threads = th)
    expect_silent(run(11))
    expect_silent(run(10))
    expect_error(run(9), class = "zuactglm_error_size")
  }
})
