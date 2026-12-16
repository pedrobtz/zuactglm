# The Tweedie profile likelihood of act_tweedie(NULL) (D9) against statmod's
# Tweedie glm and mgcv's Tweedie density, run by .github/workflows/compare.yaml
# (never by the package's tests). At each grid power the fit's log-likelihood
# must equal sum(mgcv::ldTweedie()) at statmod's fitted means and Pearson
# dispersion, phi / w for a row of prior weight w (#55), and the power chosen
# from data simulated at 1.5 must be 1.5. The refit's standard errors and
# dispersion must equal summary() of statmod's glm (#61).
for (pkg in c("statmod", "mgcv"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("%s is required for tools/compare/tweedie.R", pkg))

library(zuactglm)

rcpg <- function(mu, phi, p) {
  lam <- mu^(2 - p) / (phi * (2 - p))
  shape <- (2 - p) / (p - 1)
  scale <- phi * (p - 1) * mu^(p - 1)
  N <- rpois(length(mu), lam)
  vapply(seq_along(mu), function(i)
    if (N[i] == 0) 0 else sum(rgamma(N[i], shape = shape, scale = scale[i])), numeric(1))
}

profile_ref <- function(d, grid, weights) {
  vapply(grid, function(p) {
    g <- glm(y ~ a + x, family = statmod::tweedie(p, link.power = 0),
             offset = log(exposure), weights = weights, data = d,
             control = glm.control(epsilon = 1e-12, maxit = 100))
    phi <- summary(g)$dispersion
    sum(mgcv::ldTweedie(d$y, fitted(g), p = p, phi = phi / weights)[, 1])
  }, numeric(1))
}

set.seed(2026)
n <- 3000
d <- data.frame(x = runif(n), a = factor(sample(letters[1:3], n, TRUE)),
                exposure = runif(n, 0.5, 1), w = runif(n, 0.5, 2))
mu <- d$exposure * exp(0.5 + d$x + 0.3 * (d$a == "b"))
for (case in c("unit weights", "prior weights")) {
  weighted <- case == "prior weights"
  w <- if (weighted) d$w else rep(1, n)
  d$y <- rcpg(mu, 2 / w, 1.5)
  fit <- if (weighted) {
    act_fit(y ~ t_nominal(a) + t_linear(x), family = act_tweedie(NULL),
            offset = log(exposure), weights = w, data = d)
  } else {
    act_fit(y ~ t_nominal(a) + t_linear(x), family = act_tweedie(NULL),
            offset = log(exposure), data = d)
  }
  ref <- profile_ref(d, fit$tweedie$grid, w)
  rel <- max(abs(fit$tweedie$loglik - ref) / abs(ref))
  cat(sprintf("%s: power %.1f (simulated at 1.5), max relative log-likelihood difference %.3g\n",
              case, fit$tweedie$power, rel))
  # The fits stop at their own tolerances, so the means and the Pearson
  # dispersions agree to about 1e-9; the densities agree to 1e-13.
  if (rel > 1e-8) stop(sprintf("%s: the Tweedie profile differs from statmod and mgcv", case))
  if (!isTRUE(all.equal(fit$tweedie$power, 1.5)))
    stop(sprintf("%s: the Tweedie power was not recovered", case))
}

# act_refit() of a lasso Tweedie fit: Pearson's dispersion and the Wald
# standard errors of statmod's glm on the same terms (nothing merged at this
# lambda), with prior weights. tol as tight as glm's epsilon.
d$y <- rcpg(mu, 2 / d$w, 1.5)
fit <- act_fit(y ~ t_nominal(a, penalty = "lasso") + t_linear(x), family = act_tweedie(1.5),
               offset = log(exposure), weights = w, data = d, lambda = 1e-4, tol = 1e-14)
r <- act_refit(fit)
d$a <- relevel(d$a, fit$structure[[1]]$base)
g <- glm(y ~ a + x, family = statmod::tweedie(1.5, link.power = 0), offset = log(exposure),
         weights = w, data = d, control = glm.control(epsilon = 1e-14, maxit = 100))
s <- summary(g)
rel_se <- max(abs(r$se - s$coefficients[, 2]) / s$coefficients[, 2])
rel_disp <- abs(r$dispersion - s$dispersion) / s$dispersion
cat(sprintf("refit: max relative SE difference %.3g, dispersion %.3g\n", rel_se, rel_disp))
if (length(r$se) != nrow(s$coefficients) || rel_se > 1e-8 || rel_disp > 1e-8)
  stop("the Tweedie refit's standard errors differ from statmod")
cat("tools/compare/tweedie.R: OK\n")
