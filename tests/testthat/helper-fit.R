fit_fixture <- function(n = 400L, seed = 42L) {
  withr::local_seed(seed)
  d <- data.frame(
    x = rnorm(n), v = runif(n),
    a = factor(sample(letters[1:3], n, TRUE)),
    b = factor(sample(LETTERS[1:4], n, TRUE)),
    exposure = runif(n, 0.5, 1)
  )
  d$y <- rpois(n, 0.3 * d$exposure)
  d
}

# Relative difference of the link-scale predictions against a glm oracle.
link_diff <- function(fit, g, data) {
  max(abs(predict(fit, data) - (g$linear.predictors - model.offset(model.frame(g)))))
}

# The glm() oracle (#123): glm() at epsilon = 1e-14, then restarted from its
# own coefficients, one Fisher step a restart, until a step moves no
# coefficient by more than 1e-11 relative (to 1e-4 of the largest, for a
# coefficient near zero). glm()'s deviance test, even at
# 1e-14, stops Fisher scoring on a non-canonical link (Gamma, inverse
# Gaussian, quasi and Tweedie under the log link, which converge linearly)
# 1e-8 to 1e-7 from the optimum; on a canonical link the first restart
# already moves nothing. Called as glm() is, and evaluated in the caller's
# frame, so the formula, data, weights and offset are read as glm() reads
# them; any control given is replaced.
glm_tight <- function(...) {
  call <- match.call()
  call[[1L]] <- quote(stats::glm)
  call$control <- quote(stats::glm.control(epsilon = 1e-14, maxit = 100))
  env <- parent.frame()
  g <- eval(call, env)
  for (i in seq_len(200L)) {
    b <- coef(g)
    call$start <- ifelse(is.na(b), 0, b) # an aliased column starts at 0
    g <- eval(call, env)
    size <- pmax(abs(b), 1e-4 * max(abs(b), na.rm = TRUE))
    if (all(abs(coef(g) - b) <= 1e-11 * size, na.rm = TRUE)) return(g)
  }
  stop("the glm() oracle did not settle in 200 restarts")
}
