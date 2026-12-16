# Fixtures for stage 5 (path, folds, CV, refit).
path_fixture <- function(n = 300L, seed = 2027L) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))
  d
}

cv_fixture <- function(n = 300L, seed = 31L) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1),
                  g = sample(paste0("pol", 1:60), n, replace = TRUE))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))
  d
}

# Independent Tweedie log density (D9, #55): the compound Poisson-gamma
# mixture with mean mu and dispersion phi, N ~ Poisson(mu^(2-p) / (phi (2-p)))
# claims, each gamma with shape (2-p)/(p-1) and scale phi (p-1) mu^(p-1),
# summed with R's own dpois() and dgamma() in logs over every claim count up
# to J, so it shares no code and no truncation rule with the package. The
# caller chooses J well above the series' largest term, near
# y^(2-p) / (phi (2-p)).
tweedie_logdens_ref <- function(y, mu, phi, p, J = 3000L) {
  n <- length(y)
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  lam <- mu^(2 - p) / (phi * (2 - p))
  shape <- (2 - p) / (p - 1)
  scale <- phi * (p - 1) * mu^(p - 1)
  vapply(seq_len(n), function(i) {
    if (y[i] == 0) return(dpois(0, lam[i], log = TRUE))
    lt <- dpois(1:J, lam[i], log = TRUE) +
      dgamma(y[i], shape = (1:J) * shape, scale = scale[i], log = TRUE)
    m <- max(lt)
    m + log(sum(exp(lt - m)))
  }, numeric(1))
}

# Independent profile log-likelihood (D9): Pearson's dispersion with n - k
# degrees of freedom, as summary.glm() takes it, and a prior weight w giving
# a row the dispersion phi / w.
tweedie_ll <- function(y, mu, p, k, w = rep(1, length(y))) {
  phi <- sum(w * (y - mu)^2 / mu^p) / (length(y) - k)
  sum(tweedie_logdens_ref(y, mu, phi / w, p))
}

# A compound Poisson-gamma sample: exactly Tweedie with mean mu, dispersion
# phi and power p in (1, 2).
rtweedie_cpg <- function(mu, phi, p) {
  lam <- mu^(2 - p) / (phi * (2 - p))
  shape <- (2 - p) / (p - 1)
  scale <- phi * (p - 1) * mu^(p - 1)
  N <- rpois(length(mu), lam)
  vapply(seq_along(mu), function(i)
    if (N[i] == 0) 0 else sum(rgamma(N[i], shape = shape, scale = scale[i])), numeric(1))
}


cv_weak_fixture <- function(n = 300L, seed = 31L) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1),
                  g = sample(paste0("pol", 1:60), n, replace = TRUE))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.3 * d$x1))
  d
}
