# Fixtures for stage 4 (fused and spline terms).
fused_fixture <- function(n = 400L, seed = 11L) {
  set.seed(seed)
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  data.frame(
    y = rpois(n, exp(0.3 + 0.2 * as.integer(f))),
    f = f,
    x = rnorm(n),
    exposure = runif(n, 0.5, 1)
  )
}

spline_fixture <- function(n = 300L, seed = 7L) {
  set.seed(seed)
  x <- runif(n, 0, 10)
  data.frame(
    y = rpois(n, exp(0.5 + sin(x / 2))),
    x = x,
    f = factor(sample(letters[1:4], n, TRUE)),
    exposure = runif(n, 0.5, 1)
  )
}
