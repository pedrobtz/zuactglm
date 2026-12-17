# Inputs for the C family kernels (#39): extreme and seeded linear predictors,
# responses with zeros, prior weights and offsets.
family_inputs <- function(n = 2600L) {
  withr::local_seed(39)
  eta <- c(-800, -40, 0, 30, rnorm(n - 4L, sd = 2))
  list(
    eta = eta,
    y = c(0, 0, 1, 2, rpois(n - 4L, 1.3) * runif(n - 4L, 0.5, 2)),
    wt = runif(n, 0.1, 3),
    ok = rnorm(n, sd = 0.5)
  )
}
