# Data for test-zero-tol.R (#119): three levels of unequal size, a slope and
# exposure, seeded.
zero_tol_data <- function(seed) {
  withr::local_seed(seed)
  n <- 800L
  d <- data.frame(f = factor(sample(c("a", "b", "c"), n, TRUE, c(0.5, 0.3, 0.2))),
                  x = rnorm(n), exposure = runif(n, 0.2, 1))
  d$y <- rpois(n, d$exposure * exp(-1 + 0.4 * (d$f == "b") - 0.3 * (d$f == "c") + 0.2 * d$x))
  d
}
