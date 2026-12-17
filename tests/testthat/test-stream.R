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

test_that("coefficients are bit-identical across thread counts (#86)", {
  # Threads split the rows by 1024-row block, so the data has five blocks,
  # and the fits run on more than one thread wherever OpenMP is built.
  skip_if_serial()
  d <- stream_fixture(5000L)
  form <- y ~ t_nominal(g) + t_linear(x1, penalty = "lasso") + t_linear(x2) +
    t_linear(x3)
  ref <- act_fit(form, poisson(), offset = log(exposure), data = d,
                 lambda = 0.01, threads = 1L)
  expect_identical(ref$threads, 1L)
  for (th in c(2L, 8L)) {
    f <- act_fit(form, poisson(), offset = log(exposure), data = d,
                 lambda = 0.01, threads = th)
    expect_gt(f$threads, 1L)
    expect_identical(unname(coef(f)), unname(coef(ref)))
    expect_identical(f$deviance, ref$deviance)
  }
})

test_that("coefficients are bit-identical across batch sizes", {
  d <- stream_fixture()
  form <- y ~ t_nominal(g) + t_linear(x1, penalty = "lasso") + t_linear(x2) +
    t_linear(x3)
  ref <- act_fit(form, poisson(), offset = log(exposure), data = d,
                 lambda = 0.01, threads = 1L)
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

test_that("streamed batches keep each factor's declared level order (#60)", {
  withr::local_seed(7)
  n <- 3000L
  lv <- c("low", "mid", "high")
  a <- factor(sample(lv, n, TRUE), levels = lv, ordered = TRUE)
  a[1:1000] <- sample(c("mid", "high"), 1000, TRUE) # the first batch has no "low"
  b <- factor(sample(c("p", "q", "r"), n, TRUE))
  b[1:1000] <- sample(c("q", "r"), 1000, TRUE)
  d <- data.frame(y = rpois(n, exp(-1 + c(low = 0, mid = 0.3, high = 0.6)[as.character(a)])),
                  a = a, b = b)
  form <- y ~ t_fused(a) + t_nominal(b)
  mem <- act_fit(form, family = poisson(), data = d, lambda = 0.5)
  # Each batch carries only the levels it holds, as a per-batch arrow
  # dictionary does.
  parts <- lapply(1:3, function(i) {
    p <- d[((i - 1L) * 1000L + 1L):(i * 1000L), ]
    p$a <- droplevels(p$a)
    p$b <- droplevels(p$b)
    p
  })
  st <- act_fit(form, family = poisson(), data = function() parts, lambda = 0.5)
  expect_identical(st$structure, mem$structure)
  expect_identical(coef(st), coef(mem))
  expect_identical(st$deviance, mem$deviance)
  expect_identical(predict(st, d), predict(mem, d))
  expect_identical(act_refit(st)$coefficients, act_refit(mem)$coefficients)
  skip_if_not_installed("zuarrow")
  mk <- function(df) zuarrow::arrow_read(zuarrow::arrow_write(df), lazy = TRUE)
  arrow_parts <- lapply(parts, mk)
  sa <- act_fit(form, family = poisson(), data = function() arrow_parts, lambda = 0.5)
  expect_identical(sa$structure, mem$structure)
  expect_identical(coef(sa), coef(mem))
})

test_that("batches whose ordered levels conflict or leave the order open are refused (#60)", {
  lv <- c("low", "mid", "high")
  mk <- function(levels, values) {
    data.frame(y = c(0, 1, 2, 1), a = factor(values, levels = levels, ordered = TRUE))
  }
  form <- y ~ t_fused(a)
  # The same levels in another order.
  swapped <- list(mk(lv, c("low", "mid", "high", "mid")),
                  mk(rev(lv), c("low", "mid", "high", "high")))
  expect_error(act_fit(form, poisson(), data = function() swapped),
               class = "zuactglm_error_data")
  # No batch says whether "low" comes before or after "high".
  open <- list(mk(c("low", "mid"), c("low", "mid", "mid", "low")),
               mk(c("high", "mid"), c("high", "mid", "high", "mid")))
  expect_error(act_fit(form, poisson(), data = function() open),
               class = "zuactglm_error_data")
  # An ordered factor in one batch and an unordered one in another.
  mixed <- list(mk(lv, c("low", "mid", "high", "mid")),
                data.frame(y = c(1, 0), a = factor(c("low", "high"), levels = lv)))
  expect_error(act_fit(form, poisson(), data = function() mixed),
               class = "zuactglm_error_data")
})

test_that("batches with other columns, and a source that fails, are data errors (#84)", {
  d <- stream_fixture()
  form <- y ~ t_linear(x1) + t_linear(x2)
  other <- d[101:200, ]
  names(other)[names(other) == "x2"] <- "x2b"
  err <- expect_error(act_fit(form, poisson(), offset = log(exposure),
                              data = function() list(d[1:100, ], other)),
                      class = "zuactglm_error_data")
  expect_match(conditionMessage(err), "batch 2", fixed = TRUE)
  err <- expect_error(act_fit(form, poisson(), offset = log(exposure),
                              data = function() stop("disk gone")),
                      class = "zuactglm_error_data")
  expect_match(conditionMessage(err), "disk gone", fixed = TRUE)
})

test_that("a data function is read once per read, not called until exhausted (#95)", {
  d <- stream_fixture()
  form <- y ~ t_nominal(g) + t_linear(x1)
  f_mem <- act_fit(form, poisson(), offset = log(exposure), data = d)
  # A generator that yields one third of the rows per call, then NULL, was
  # fitted on its first chunk alone (100 of 300 rows): it is refused.
  idx <- split(seq_len(nrow(d)), rep(1:3, length.out = nrow(d)))
  k <- 0L
  gen <- function() {
    k <<- k + 1L
    if (k > 3L) NULL else d[idx[[k]], ]
  }
  expect_error(act_fit(form, poisson(), offset = log(exposure), data = gen),
               class = "zuactglm_error_data")
  # A function returning the whole data frame is the in-memory fit.
  f_df <- act_fit(form, poisson(), offset = log(exposure), data = function() d)
  expect_identical(f_df$coefficients, f_mem$coefficients)
  expect_identical(f_df$nobs, nrow(d))
  # The bare data frame is read twice, to see that it is the whole data; a
  # list of batches, whole by its shape, once.
  calls <- 0L
  act_fit(form, poisson(), offset = log(exposure),
          data = function() { calls <<- calls + 1L; d })
  expect_identical(calls, 2L)
  calls <- 0L
  act_fit(form, poisson(), offset = log(exposure),
          data = function() { calls <<- calls + 1L; list(d[1:150, ], d[151:300, ]) })
  expect_identical(calls, 1L)
})
