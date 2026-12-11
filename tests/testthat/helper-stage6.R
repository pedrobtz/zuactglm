# Fixture for stage 6 (streaming, threads, invariance).
stream_fixture <- function(n = 300L, seed = 77L) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1),
                  g = factor(sample(paste0("grp", 1:12), n, replace = TRUE)))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))
  d
}

# Formulas for the stage-6 tests, created here so their environment is the
# helper's (objects defined inside a test file are not visible to the
# shuffled test runner).
thread_form <- y ~ t_linear(x1) + t_linear(x2) + t_nominal(g)
inv_form <- y ~ t_nominal(g) + t_linear(x1) + t_linear(x2) + t_linear(x3)
