# Tweedie fits from act_tweedie() against statmod::tweedie, run by
# .github/workflows/compare.yaml (never by the package's tests).
if (!requireNamespace("statmod", quietly = TRUE))
  stop("statmod is required for tools/compare/glm.R")

library(zuactglm)

# statmod's glm restarted from its own coefficients until a Fisher step moves
# none by more than 1e-11 relative: the log link is not canonical for the
# Tweedie, so IRLS converges linearly, and glm()'s deviance test stops it
# 1e-8 to 1e-7 from the optimum even at epsilon = 1e-14 (D47, #123).
glm_settled <- function(formula, family, data, offset) {
  ctl <- glm.control(epsilon = 1e-10, maxit = 100)
  data$.off <- offset # glm() reads its offset from the data
  g <- glm(formula, family = family, offset = .off, data = data, control = ctl)
  for (i in seq_len(200L)) {
    b <- coef(g)
    g <- glm(formula, family = family, offset = .off, data = data, start = b, control = ctl)
    if (all(abs(coef(g) - b) <= 1e-11 * abs(b))) return(g)
  }
  stop("statmod's glm did not settle in 200 restarts")
}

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
  d$a <- relevel(d$a, fit$structure[[1]]$base)
  ref <- glm_settled(y ~ a + x, statmod::tweedie(p, link.power = 0), d, log(d$exposure))
  # Every coefficient, the link scale and the deviance to 1e-8 relative.
  rel_coef <- max(abs(coef(fit) - coef(ref)) / abs(coef(ref)))
  rel <- max(abs(predict(fit, d) - (ref$linear.predictors - log(d$exposure))) /
               pmax(1, abs(ref$linear.predictors - log(d$exposure))))
  cat(sprintf(paste("power %.1f: max relative coefficient difference %.3g, link %.3g,",
                    "deviance %.6f vs %.6f\n"), p, rel_coef, rel, fit$deviance, ref$deviance))
  if (rel_coef > 1e-8 || rel > 1e-8 ||
      abs(fit$deviance - ref$deviance) > 1e-8 * (0.1 + abs(ref$deviance)))
    stop(sprintf("Tweedie power %.1f differs from statmod", p))
}
cat("tools/compare/glm.R: OK\n")
