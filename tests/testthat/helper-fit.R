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
