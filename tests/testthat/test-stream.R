# Stage 6: streaming — `data` as a function returning batches (D6), and the
# batched accumulation behind it.

test_that("a function returning batches fits bit-identically to in-memory data", {
  d <- stream_fixture()
  form <- y ~ t_nominal(g) + t_linear(x1, penalty = "lasso") + t_linear(x2)
  f_mem <- act_fit(form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  batches <- list(d[1:100, ], d[101:200, ], d[201:300, ])
  f_str <- act_fit(form, poisson(), offset = log(exposure),
                   data = function() batches, lambda = 0.01)
  expect_identical(unname(coef(f_str)), unname(coef(f_mem)))
  expect_identical(f_str$deviance, f_mem$deviance)
  # A single data frame (not wrapped in a list) is accepted too.
  f_one <- act_fit(form, poisson(), offset = log(exposure),
                   data = function() d, lambda = 0.01)
  expect_identical(unname(coef(f_one)), unname(coef(f_mem)))
})

test_that("coefficients are bit-identical across thread counts and batch sizes", {
  d <- stream_fixture()
  form <- y ~ t_nominal(g) + t_linear(x1, penalty = "lasso") + t_linear(x2) +
    t_linear(x3)
  ref <- act_fit(form, poisson(), offset = log(exposure), data = d,
                 lambda = 0.01, threads = 1L)
  for (th in c(2L, 8L)) {
    f <- act_fit(form, poisson(), offset = log(exposure), data = d,
                 lambda = 0.01, threads = th)
    expect_identical(unname(coef(f)), unname(coef(ref)))
  }
  for (bs in c(50L, 137L, 4096L)) {
    f <- withr::with_options(list(zuactglm.batch_size = bs),
                             act_fit(form, poisson(), offset = log(exposure),
                                     data = d, lambda = 0.01, threads = 4L))
    expect_identical(unname(coef(f)), unname(coef(ref)))
    expect_identical(f$deviance, ref$deviance)
  }
})

test_that("zuarrow record batches stream through the same path", {
  skip_if_not_installed("zuarrow")
  d <- stream_fixture()
  form <- y ~ t_nominal(g) + t_linear(x1) + t_linear(x2)
  f_mem <- act_fit(form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  # Arrow stream handles, not data frames, to exercise the conversion path.
  mk <- function(df) zuarrow::arrow_read(zuarrow::arrow_write(df), lazy = TRUE)
  batches <- lapply(list(d[1:120, ], d[121:300, ]), mk)
  f_str <- act_fit(form, poisson(), offset = log(exposure),
                   data = function() batches, lambda = 0.01)
  expect_identical(unname(coef(f_str)), unname(coef(f_mem)))
})

test_that("a bad batch mid-stream is refused with a data error and no fit", {
  d <- stream_fixture()
  form <- y ~ t_linear(x1) + t_linear(x2)
  expect_error(act_fit(form, poisson(), offset = log(exposure),
                       data = function() list(d[1:100, ], 42), lambda = 0.01),
               class = "zuactglm_error_data")
  expect_error(act_fit(form, poisson(), offset = log(exposure),
                       data = function() 42, lambda = 0.01),
               class = "zuactglm_error_data")
  expect_error(act_fit(form, poisson(), offset = log(exposure),
                       data = function() "not batches", lambda = 0.01),
               class = "zuactglm_error_data")
})
