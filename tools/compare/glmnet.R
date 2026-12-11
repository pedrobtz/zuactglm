# One lambda on penalised linear terms against glmnet, run by
# .github/workflows/compare.yaml (never by the package's tests).
if (!requireNamespace("glmnet", quietly = TRUE))
  stop("glmnet is required for tools/compare/glmnet.R")

library(zuactglm)
set.seed(2027)
n <- 500
d <- data.frame(
  x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
  exposure = runif(n, 0.5, 1)
)
d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))

X <- cbind(d$x1, d$x2, d$x3)
lambda_g <- 0.05 # glmnet scale; zuactglm minimises deviance + lambda * penalty,
# glmnet's poisson objective is deviance / n + lambda * penalty, so lambda = n * lambda_g.
fit <- act_fit(y ~ t_linear(x1, penalty = "lasso") +
                 t_linear(x2, penalty = "lasso") +
                 t_linear(x3, penalty = "lasso"),
               family = poisson(), offset = log(exposure), data = d,
               lambda = n * lambda_g)
ref <- glmnet::glmnet(X, d$y, family = "poisson", offset = log(d$exposure),
                      lambda = lambda_g, standardize = FALSE, intercept = TRUE,
                      maxit = 10000, thresh = 1e-12)
rel <- max(abs(coef(fit) - as.vector(coef(ref))) /
             pmax(1, abs(as.vector(coef(ref)))))
cat(sprintf("glmnet lambda %.3g: max relative coefficient difference %.3g\n",
            lambda_g, rel))
if (rel > 1e-6)
  stop(sprintf("penalised fit differs from glmnet by %.3g", rel))
cat("tools/compare/glmnet.R: OK\n")
