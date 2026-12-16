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
lambda_g <- 0.05 # glmnet scale; zuactglm minimises deviance / 2 + lambda * penalty,
# glmnet's poisson objective is (deviance / 2) / n + lambda * penalty, so lambda = n * lambda_g.
# zuactglm scales lasso weights by each column's null-fit weighted sd (§6.4);
# divide it out with weight = so the objective is glmnet's standardize = FALSE.
g0 <- glm(y ~ 1, family = poisson(), offset = log(exposure), data = d)
w0 <- weights(g0, type = "working") # null-fit IRLS weights, computed by glm
sd_x <- sapply(d[c("x1", "x2", "x3")], function(v) {
  m <- sum(w0 * v) / sum(w0)
  sqrt(sum(w0 * (v - m)^2) / sum(w0))
})
fit <- act_fit(y ~ t_linear(x1, penalty = "lasso", weight = 1 / sd_x[1]) +
                 t_linear(x2, penalty = "lasso", weight = 1 / sd_x[2]) +
                 t_linear(x3, penalty = "lasso", weight = 1 / sd_x[3]),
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

# The whole λ path: with §6.4 weights divided out and the same grid shape,
# coefficients along the path equal glmnet's (λ_ours = n * λ_glmnet).
path <- act_fit(y ~ t_linear(x1, penalty = "lasso", weight = 1 / sd_x[1]) +
                   t_linear(x2, penalty = "lasso", weight = 1 / sd_x[2]) +
                   t_linear(x3, penalty = "lasso", weight = 1 / sd_x[3]),
                 family = poisson(), offset = log(exposure), data = d,
                 lambda = "path", nlambda = 50L, lambda.min.ratio = 0.01)
pth <- act_path(path)
# glmnet on our λ grid (λ_ours = n * λ_glmnet), so the paths are compared at
# matched λ rather than at each package's own λ_max.
ref_path <- glmnet::glmnet(X, d$y, family = "poisson", offset = log(d$exposure),
                           lambda = pth$lambda / n,
                           standardize = FALSE, intercept = TRUE,
                           maxit = 10000, thresh = 1e-12)
lam_g <- as.vector(ref_path$lambda)          # descending
lam_o <- pth$lambda                          # descending
coef_g <- as.matrix(coef(ref_path))[-1, , drop = FALSE] # drop intercept
if (length(lam_o) != length(lam_g))
  stop("path lengths differ from glmnet's")
rel_path <- max(abs(pth$coefficients[-1, , drop = FALSE] - coef_g) /
                  pmax(1, abs(coef_g)))
cat(sprintf("path over %d lambdas: max relative coefficient difference %.3g\n",
            length(lam_g), rel_path))
if (rel_path > 1e-6)
  stop(sprintf("path differs from glmnet by %.3g", rel_path))
cat("tools/compare/glmnet.R: OK\n")
