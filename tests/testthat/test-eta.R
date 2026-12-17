# #39: the linear predictor and the batched accumulation are computed in C
# over the encoding's columns, without copying a batch.

test_that("the C linear predictor equals the R computation to the bit (#39)", {
  d <- eta_fixture()
  enc <- encode_eta_fixture(d)
  expect_setequal(vapply(enc$specs, `[[`, "", "kind"),
                  c("linear", "nominal", "fused", "spline", "inter"))
  withr::local_seed(391)
  for (i in 1:3) {
    beta <- rnorm(enc$k, sd = 10^(i - 2))
    base <- log(d$exposure) + enc$fixed_offset
    ref <- eta_reference(enc, beta, base)
    expect_identical(zuactglm:::act_eta(enc, beta, log(d$exposure)), ref)
    # Rows are split across threads by block; no value changes (D7).
    for (th in c(2L, 3L, 8L))
      expect_identical(zuactglm:::act_eta(enc, beta, log(d$exposure), threads = th), ref)
  }
  # Without the t_fixed() offsets, as predict() asks.
  expect_identical(zuactglm:::act_eta(enc, beta, rep(0, nrow(d)), include_fixed = FALSE),
                   eta_reference(enc, beta, rep(0, nrow(d))))
  # Zero rows give an empty predictor.
  enc0 <- zuactglm:::act_subset_enc(enc, integer(0))
  expect_identical(zuactglm:::act_eta(enc0, beta, numeric(0)), numeric(0))
})

test_that("the C linear predictor reads an interaction coded by its two levels (#39)", {
  fx <- accumulation_fixture(2189L)
  cols <- fx$batch(seq_len(2189L))[[1]]
  withr::local_seed(392)
  beta <- rnorm(ncol(fx$X))
  base <- rnorm(2189L)
  # The fixture's model matrix carries the same columns, so X beta is the
  # predictor up to the order of the sums.
  eta <- .Call(zuactglm:::C_zag_eta_rows, fx$widths, fx$strides, cols, beta, base, 1L)
  expect_equal(eta, base + as.vector(fx$X %*% beta), tolerance = 1e-13)
  # In the core's order: the intercept, x, v, the two factors, then the
  # interaction's cell for left level b and right level a, coefficient
  # 8 + (b - 1) * 2 + a.
  ref <- base + beta[1] * cols[[1]]
  ref <- ref + beta[2] * cols[[2]]
  ref <- ref + beta[3] * cols[[3]]
  for (j in 4:5) {
    sel <- cols[[j]] > 0L
    off <- c(3L, 5L)[j - 3L]
    ref[sel] <- ref[sel] + beta[off + cols[[j]][sel]]
  }
  sel <- cols[[6]][[1]] > 0L & cols[[6]][[2]] > 0L
  ref[sel] <- ref[sel] + beta[8L + (cols[[6]][[1]][sel] - 1L) * 2L + cols[[6]][[2]][sel]]
  expect_identical(eta, ref)
  expect_identical(.Call(zuactglm:::C_zag_eta_rows, fx$widths, fx$strides, cols, beta, base, 4L),
                   eta)
})

test_that("the C linear predictor refuses codes outside a term and malformed input (#39)", {
  eta <- function(cols, beta = c(0.5, 1), base = c(0, 0), widths = 2L, strides = 0L)
    .Call(zuactglm:::C_zag_eta_rows, widths, strides, cols, beta, base, 1L)
  expect_identical(eta(list(c(0L, 2L))), c(0, 1))
  expect_error(eta(list(c(0L, 3L))), class = "zuactglm_error_data")
  expect_error(eta(list(c(0L, -1L))), class = "zuactglm_error_data")
  expect_error(eta(list(c(0L, NA_integer_))), class = "zuactglm_error_data")
  expect_error(eta(list(c(0L, 1L)), beta = 1), class = "zuactglm_error_data")
  expect_error(eta(list(c(0L, 1L)), base = c(0L, 0L)), class = "zuactglm_error_data")
  expect_error(eta(list(c(0L, 1L, 1L))), class = "zuactglm_error_data")
  expect_error(eta(list(c(0, 1))), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_eta_rows, 2L, 0L, list(c(0L, 1L)), c(0.5, 1), c(0, 0), 0L),
               class = "zuactglm_error_data")
})

test_that("batch windows over the columns equal the cut batches to the bit (#39)", {
  fx <- accumulation_fixture(2189L)
  rows <- seq_len(2189L)
  cols <- fx$batch(rows)[[1]]
  rows_acc <- function(size, threads = 1L, budget = Inf)
    .Call(zuactglm:::C_zag_accumulate_rows, fx$widths, fx$strides, cols, fx$w, fx$z,
          as.integer(size), budget, as.integer(threads))
  for (size in c(1L, 7L, 1023L, 1024L, 1025L, 4096L, 1e6L)) {
    cut <- split(rows, (rows - 1L) %/% size)
    ref <- act_accumulate_blocks(fx$widths, fx$strides, lapply(cut, fx$batch))
    expect_identical(rows_acc(size), ref)
    expect_identical(rows_acc(size, threads = 3L), ref)
  }
  expect_equal(rows_acc(4096L)$hessian, crossprod(fx$X * sqrt(fx$w)), tolerance = 1e-12)
  # The same budget straddle as the batch list (#39 keeps the cap).
  k <- sum(fx$widths)
  bytes <- 8 * (k * (k + 1) + k^2)
  expect_error(rows_acc(4096L, budget = bytes - 1), class = "zuactglm_error_size")
  expect_identical(rows_acc(4096L, budget = bytes), rows_acc(4096L))
})

test_that("batch windows refuse a bad batch size and mismatched rows (#39)", {
  fx <- accumulation_fixture(64L)
  cols <- fx$batch(seq_len(64L))[[1]]
  acc <- function(size = 16L, w = fx$w, z = fx$z, cols_ = cols)
    .Call(zuactglm:::C_zag_accumulate_rows, fx$widths, fx$strides, cols_, w, z, size, Inf, 1L)
  for (bad in list(0L, -1L, NA_integer_, 16, c(16L, 16L), "16"))
    expect_error(acc(size = bad), class = "zuactglm_error_data")
  expect_error(acc(w = fx$w[-1]), class = "zuactglm_error_data")
  expect_error(acc(w = as.integer(round(fx$w))), class = "zuactglm_error_data")
  short <- cols
  short[[2]] <- short[[2]][-1]
  expect_error(acc(cols_ = short), class = "zuactglm_error_data")
  bad_w <- fx$w
  bad_w[40] <- NaN
  expect_error(acc(w = bad_w), class = "zuactglm_error_data")
})
