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
