# Tweedie fits from act_tweedie() against statmod::tweedie, run by
# .github/workflows/compare.yaml (never by the package's tests).
if (!requireNamespace("statmod", quietly = TRUE))
  stop("statmod is required for tools/compare/glm.R")

library(zuactglm)
set.seed(2026)
n <- 600
d <- data.frame(
  x = rnorm(n),
  a = factor(sample(letters[1:3], n, TRUE)),
  exposure = runif(n, 0.5, 1)
)
for (p in c(1.2, 1.5, 1.8)) {
  # Compound Poisson-gamma sample, which is exactly Tweedie with 1 < p < 2:
  # N ~ Poisson(lambda), severity ~ Gamma(shape, scale),
  # p = (shape + 2) / (shape + 1), mu = lambda * shape * scale.
  shape <- (2 - p) / (p - 1)
  lambda <- 2 * d$exposure
  scale <- 1 / shape # so that mu = lambda * shape * scale = 2 * exposure
  N <- rpois(n, lambda)
  d$y <- vapply(N, function(k) if (k == 0) 0 else sum(rgamma(k, shape = shape, scale = scale)),
                numeric(1))
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = act_tweedie(p),
                 offset = log(exposure), data = d)
  ref <- glm(y ~ a + x, family = statmod::tweedie(p, link.power = 0),
             offset = log(exposure), data = d)
  # Same fit, possibly different base level: compare on the link scale.
  rel <- max(abs(predict(fit, d) - (ref$linear.predictors - log(d$exposure))) /
               pmax(1, abs(ref$linear.predictors - log(d$exposure))))
  cat(sprintf("power %.1f: max relative link difference %.3g, deviance %.6f vs %.6f\n",
              p, rel, fit$deviance, ref$deviance))
  # Deviance to 1e-8 relative; the link scale to 1e-4, the convergence
  # tolerance glm itself stops at.
  if (rel > 1e-4 || abs(fit$deviance - ref$deviance) > 1e-8 * (0.1 + abs(ref$deviance)))
    stop(sprintf("Tweedie power %.1f differs from statmod", p))
}
cat("tools/compare/glm.R: OK\n")
