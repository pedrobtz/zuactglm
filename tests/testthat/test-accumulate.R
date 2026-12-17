test_that("weighted level-basis equations agree with a dense model matrix", {
  f <- accumulation_fixture(271L)
  ans <- act_accumulate_blocks(f$widths, f$strides, list(f$batch(1:271)))
  weighted <- f$X * sqrt(f$w)
  expect_equal(ans$hessian, crossprod(weighted), tolerance = 1e-12)
  expect_equal(ans$rhs, drop(crossprod(weighted, f$z * sqrt(f$w))),
               tolerance = 1e-12)
})

test_that("block terms meet factors and linear terms as in X'WX (#39)", {
  f <- block_fixture(3100L)
  rows <- seq_along(f$z)
  ans <- act_accumulate_blocks(f$widths, f$strides, list(f$batch(rows)))
  weighted <- f$X * sqrt(f$w)
  expect_equal(ans$hessian, crossprod(weighted), tolerance = 1e-12)
  expect_equal(ans$rhs, drop(crossprod(weighted, f$z * sqrt(f$w))), tolerance = 1e-12)
  cuts <- c(0L, 1L, 1000L, 1024L, 2048L, 2049L, 3100L)
  batches <- lapply(split(rows, cut(rows, cuts)), f$batch)
  for (threads in c(1L, 2L, 3L, 8L)) {
    expect_identical(act_accumulate_blocks(f$widths, f$strides, batches, threads = threads), ans)
  }
})

test_that("global block sums are bit-identical across arbitrary batch cuts", {
  f <- accumulation_fixture(2189L)
  rows <- seq_along(f$z)
  whole <- act_accumulate_blocks(f$widths, f$strides, list(f$batch(rows)))
  cuts <- c(0L, 1L, 1023L, 1024L, 1025L, 2047L, 2048L, 2189L)
  batches <- lapply(split(rows, cut(rows, cuts)), f$batch)
  expect_identical(act_accumulate_blocks(f$widths, f$strides,
                                     c(list(f$batch(integer())), batches)), whole)
  # At the first block's end the sum is 2^54. The next block sums to 4,
  # while ordinary row-wise addition would lose each unit to rounding.
  batch <- function(z) list(list(rep(1, length(z))), rep(1, length(z)), z)
  z <- c(rep(0, 1023), 2^54, rep(1, 4))
  for (n in 1023:1025) {
    ans <- act_accumulate_blocks(1L, -1L,
                             list(batch(z[seq_len(n)]), batch(z[-seq_len(n)])))
    expect_identical(ans$rhs, 2^54 + 4)
  }
})

test_that("threads add the block sums in block order wherever a batch starts (#39)", {
  # Blocks sum to 2^54, 2, 2 and 0: in block order each 2 is lost to
  # rounding, while any other order would reach 2^54 + 4.
  z <- numeric(4L * 1024L)
  z[c(1L, 1025L, 2049L)] <- c(2^54, 2, 2)
  ones <- rep(1, length(z))
  rows_acc <- function(size, threads)
    .Call(zuactglm:::C_zag_accumulate_rows, 1L, -1L, list(ones), ones, z,
          as.integer(size), Inf, as.integer(threads))
  for (threads in c(1L, 2L, 3L, 4L, 8L)) {
    for (size in c(1L, 1000L, 1024L, 1025L, 2048L, 4096L)) {
      expect_identical(rows_acc(size, threads)$rhs, 2^54)
    }
  }
  # A batch on a block boundary goes to the threads whole; one starting
  # inside a block first completes it.
  f <- accumulation_fixture(9L * 1024L + 300L)
  rows <- seq_along(f$z)
  ref <- act_accumulate_blocks(f$widths, f$strides, list(f$batch(rows)), threads = 1L)
  for (cuts in list(c(0L, 2048L, 9516L), c(0L, 1000L, 9516L),
                    c(0L, 1023L, 1024L, 6144L, 9516L))) {
    batches <- lapply(split(rows, cut(rows, cuts)), f$batch)
    for (threads in c(2L, 3L, 4L, 8L)) {
      expect_identical(act_accumulate_blocks(f$widths, f$strides, batches,
                                         threads = threads), ref)
    }
  }
})

test_that("the dense Hessian budget is straddled before allocation", {
  f <- accumulation_fixture(8L)
  batch <- list(f$batch(1:8))
  k <- sum(f$widths)
  bytes <- 8 * (k * (k + 1) + k^2)
  expect_error(act_accumulate_blocks(f$widths, f$strides, batch, bytes - 1),
               class = "zuactglm_error_size")
  at <- act_accumulate_blocks(f$widths, f$strides, batch, bytes)
  expect_equal(at$hessian, crossprod(f$X * sqrt(f$w)), tolerance = 1e-12)
  expect_identical(act_accumulate_blocks(f$widths, f$strides, batch, bytes + 1), at)
})

test_that("zero batches have zero weighted equations", {
  ans <- act_accumulate_blocks(2L, 0L, list())
  expect_identical(ans$rhs, c(0, 0))
  expect_identical(ans$hessian, matrix(0, 2L, 2L))
})
