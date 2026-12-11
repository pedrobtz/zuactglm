test_that("weighted level-basis equations agree with a dense model matrix", {
  f <- accumulation_fixture(271L)
  ans <- accumulate_blocks(f$widths, f$strides, list(f$batch(1:271)))
  weighted <- f$X * sqrt(f$w)
  expect_equal(ans$hessian, crossprod(weighted), tolerance = 1e-12)
  expect_equal(ans$rhs, drop(crossprod(weighted, f$z * sqrt(f$w))),
               tolerance = 1e-12)
})

test_that("global block sums are bit-identical across arbitrary batch cuts", {
  f <- accumulation_fixture(2189L)
  rows <- seq_along(f$z)
  whole <- accumulate_blocks(f$widths, f$strides, list(f$batch(rows)))
  cuts <- c(0L, 1L, 1023L, 1024L, 1025L, 2047L, 2048L, 2189L)
  batches <- lapply(split(rows, cut(rows, cuts)), f$batch)
  expect_identical(accumulate_blocks(f$widths, f$strides,
                                     c(list(f$batch(integer())), batches)), whole)
  # At the first block's end the sum is 2^54. The next block sums to 4,
  # while ordinary row-wise addition would lose each unit to rounding.
  batch <- function(z) list(list(rep(1, length(z))), rep(1, length(z)), z)
  z <- c(rep(0, 1023), 2^54, rep(1, 4))
  for (n in 1023:1025) {
    ans <- accumulate_blocks(1L, -1L,
                             list(batch(z[seq_len(n)]), batch(z[-seq_len(n)])))
    expect_identical(ans$rhs, 2^54 + 4)
  }
})

test_that("the dense Hessian budget is straddled before allocation", {
  f <- accumulation_fixture(8L)
  batch <- list(f$batch(1:8))
  k <- sum(f$widths)
  bytes <- 8 * (k * (k + 1) + k^2)
  expect_error(accumulate_blocks(f$widths, f$strides, batch, bytes - 1),
               class = "zuactglm_error_size")
  at <- accumulate_blocks(f$widths, f$strides, batch, bytes)
  expect_equal(at$hessian, crossprod(f$X * sqrt(f$w)), tolerance = 1e-12)
  expect_identical(accumulate_blocks(f$widths, f$strides, batch, bytes + 1), at)
})

test_that("zero batches have zero weighted equations", {
  ans <- accumulate_blocks(2L, 0L, list())
  expect_identical(ans$rhs, c(0, 0))
  expect_identical(ans$hessian, matrix(0, 2L, 2L))
})
