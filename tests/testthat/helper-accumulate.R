accumulation_fixture <- function(n) {
  i <- seq_len(n)
  a <- factor((i + i %/% 7L) %% 3L, levels = 0:2)
  b <- factor((i + i %/% 5L) %% 4L, levels = 0:3)
  x <- sin(i / 7)
  v <- (i %% 17L - 8) / 11
  w <- (i %% 11L) / 7
  z <- cos(i / 9) + x / 3
  X <- model.matrix(~ x + v + a * b)
  list(
    X = unname(X), w = w, z = z, widths = c(1L, 1L, 1L, 2L, 3L, 6L),
    strides = c(-1L, -1L, -1L, 0L, 0L, 2L),
    batch = function(rows) {
      ac <- as.integer(a[rows]) - 1L
      bc <- as.integer(b[rows]) - 1L
      # model.matrix varies the first factor fastest for a:b.
      list(list(rep(1, length(rows)), x[rows], v[rows], ac, bc, list(bc, ac)),
           w[rows], z[rows])
    }
  )
}

# Block (spline-like) terms on both sides of a factor with base rows and of
# linear terms, so that every pair of term kinds meets in the accumulation
# kernel (#39).
block_fixture <- function(n) {
  i <- seq_len(n)
  u <- (i * 37L) %% 101L / 100
  # Sparse non-negative columns, as a B-spline basis has.
  basis <- function(u, knots) {
    sapply(seq_len(length(knots) - 1L), function(k)
      pmax(0, 1 - abs(u - knots[k]) / (knots[k + 1L] - knots[k])) * (u >= knots[k] - 0.3))
  }
  B1 <- basis(u, c(0, 0.3, 0.6, 1))
  B2 <- basis((u * 7) %% 1, c(0, 0.5, 1))
  f <- (i * 5L + i %/% 11L) %% 5L # code 0 is the base
  x <- cos(i / 13)
  w <- (i %% 9L + 1) / 5
  z <- sin(i / 17) - x / 4
  X <- cbind(1, B1, outer(f, 1:4, "==") + 0, B2, x)
  list(
    X = unname(X), w = w, z = z,
    widths = c(1L, ncol(B1), 4L, ncol(B2), 1L),
    strides = c(-1L, -2L, 0L, -2L, -1L),
    batch = function(rows) {
      list(list(rep(1, length(rows)), B1[rows, , drop = FALSE], as.integer(f[rows]),
                B2[rows, , drop = FALSE], x[rows]),
           w[rows], z[rows])
    }
  )
}
