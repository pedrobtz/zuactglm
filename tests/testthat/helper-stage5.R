# Fixtures for stage 5 (path, folds, CV, refit).
path_fixture <- function(n = 300L, seed = 2027L) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))
  d
}

cv_fixture <- function(n = 300L, seed = 31L) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1),
                  g = sample(paste0("pol", 1:60), n, replace = TRUE))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))
  d
}

# Independent profile log-likelihood for the Tweedie mixture (D9), written
# out in the test rather than shared with the package.
tweedie_ll <- function(y, mu, p, w = rep(1, length(y))) {
  phi <- sum(w * (y - mu)^2 / mu^p) / (length(y) - 1L)
  a <- 1 / (2 - p); s <- phi * (2 - p)
  lam <- mu^(2 - p) / (phi * (2 - p))
  ll <- ifelse(y == 0, -lam, 0)
  pos <- y > 0
  if (any(pos)) {
    js <- 1:200
    for (i in which(pos)) {
      t <- exp(js * log(lam[i]) - lam[i] - lgamma(js + 1) +
                 (js * a - 1) * log(y[i]) - y[i] / s - js * a * log(s) - lgamma(js * a))
      ll[i] <- log(sum(t))
    }
  }
  sum(w * ll)
}


cv_weak_fixture <- function(n = 300L, seed = 31L) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1),
                  g = sample(paste0("pol", 1:60), n, replace = TRUE))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.3 * d$x1))
  d
}
