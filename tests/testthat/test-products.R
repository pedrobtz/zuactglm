# The IRLS step's small dense products in C (#39) against R's %*%.

test_that("the C map of the quadratic equals t(M) H M and t(M) g (#39)", {
  withr::local_seed(39)
  k <- 37L
  A <- matrix(rnorm(k * k), k, k)
  H <- crossprod(A) + diag(k)
  g <- rnorm(k)
  # A map like the engine's: the identity with lower-triangular blocks of ones.
  M <- diag(k)
  M[5:12, 5:12] <- lower.tri(diag(8L), diag = TRUE)
  M[20:24, 20:24] <- lower.tri(diag(5L), diag = TRUE)
  out <- .Call(zuactglm:::C_zag_map_quadratic, M, H, g)
  expect_equal(out[[1]], t(M) %*% H %*% M, tolerance = 1e-13)
  expect_equal(out[[2]], drop(t(M) %*% g), tolerance = 1e-13)
  expect_identical(out[[1]], t(out[[1]]))
  x <- rnorm(k)
  expect_equal(.Call(zuactglm:::C_zag_matvec, M, x), drop(M %*% x), tolerance = 1e-13)
  expect_equal(.Call(zuactglm:::C_zag_matvec, H, x), drop(H %*% x), tolerance = 1e-13)
  # A dense map, and the empty case.
  out <- .Call(zuactglm:::C_zag_map_quadratic, A, H, g)
  expect_equal(out[[1]], t(A) %*% H %*% A, tolerance = 1e-13)
  empty <- matrix(0, 0L, 0L)
  expect_identical(.Call(zuactglm:::C_zag_map_quadratic, empty, empty, numeric(0)),
                   list(empty, numeric(0)))
  expect_identical(.Call(zuactglm:::C_zag_matvec, empty, numeric(0)), numeric(0))
})

test_that("the C products refuse malformed input (#39)", {
  M <- diag(3L)
  expect_error(.Call(zuactglm:::C_zag_map_quadratic, M, M, 1:3), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_map_quadratic, M, M, c(1, 2)), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_map_quadratic, M[, -1], M, c(1, 2, 3)),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_map_quadratic, M, 1:9, c(1, 2, 3)),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_matvec, M, c(1, 2)), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_matvec, matrix(1L, 3L, 3L), c(1, 2, 3)),
               class = "zuactglm_error_data")
})
