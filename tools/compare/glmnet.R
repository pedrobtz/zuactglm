# Penalised linear terms against glmnet, lasso and ridge, run by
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
# scale = FALSE gives every coordinate the unit weight 1, so the lasso is
# glmnet's standardize = FALSE (D43, #85).
lasso_form <- y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
  t_linear(x3, penalty = "lasso")
fit <- act_fit(lasso_form, family = poisson(), offset = log(exposure), data = d,
               lambda = n * lambda_g, scale = FALSE)
ref <- glmnet::glmnet(X, d$y, family = "poisson", offset = log(d$exposure),
                      lambda = lambda_g, standardize = FALSE, intercept = TRUE,
                      maxit = 10000, thresh = 1e-12)
rel <- max(abs(coef(fit) - as.vector(coef(ref))) /
             pmax(1, abs(as.vector(coef(ref)))))
cat(sprintf("glmnet lambda %.3g: max relative coefficient difference %.3g\n",
            lambda_g, rel))
if (rel > 1e-6)
  stop(sprintf("penalised fit differs from glmnet by %.3g", rel))

# The whole λ path, unscaled, starts at glmnet's own λ_max (times n), and its
# coefficients equal glmnet's along the grid (λ_ours = n * λ_glmnet).
path <- act_fit(lasso_form, family = poisson(), offset = log(exposure), data = d,
                lambda = "path", nlambda = 50L, lambda.min.ratio = 0.01, scale = FALSE)
pth <- act_path(path)
own <- glmnet::glmnet(X, d$y, family = "poisson", offset = log(d$exposure),
                      standardize = FALSE, intercept = TRUE)
rel_max <- abs(pth$lambda[1] - n * own$lambda[1]) / (n * own$lambda[1])
cat(sprintf("lambda_max %.6g, glmnet's %.6g: relative difference %.3g\n",
            pth$lambda[1], n * own$lambda[1], rel_max))
if (rel_max > 1e-6)
  stop(sprintf("lambda_max differs from glmnet's by %.3g", rel_max))
# glmnet on our λ grid, so the paths are compared at matched λ rather than at
# each package's own grid.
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

# An unpenalised column (penalty.factor = 0) is in the null fit that λ_max is
# taken at, by glmnet's rule and zuactglm's (D44, #122); x3 is correlated
# with it, so the intercept-only gradient would differ. glmnet rescales
# penalty.factor to sum to the number of columns, c(0, 1, 1) to
# c(0, 1.5, 1.5), so λ_ours = 1.5 n λ_glmnet. The family object poisson()
# makes glmnet fit the unpenalised column with glm() before the path; its
# built-in "poisson" fits it more loosely, which moves its λ_max by 5e-7,
# and its path needs thresh = 1e-16 to agree to 1e-8.
d$x3u <- 0.7 * d$x1 + 0.5 * d$x3
Xu <- cbind(d$x1, d$x2, d$x3u)
unpen_form <- y ~ t_linear(x1) + t_linear(x2, penalty = "lasso") + t_linear(x3u, penalty = "lasso")
pu <- act_path(act_fit(unpen_form, family = poisson(), offset = log(exposure), data = d,
                       lambda = "path", nlambda = 30L, scale = FALSE))
own_u <- glmnet::glmnet(Xu, d$y, family = poisson(), offset = log(d$exposure),
                        penalty.factor = c(0, 1, 1), standardize = FALSE)
rel_max_u <- abs(pu$lambda[1] - 1.5 * n * own_u$lambda[1]) / pu$lambda[1]
cat(sprintf("penalty.factor 0: lambda_max %.8g, glmnet's %.8g: relative difference %.3g\n",
            pu$lambda[1], 1.5 * n * own_u$lambda[1], rel_max_u))
if (rel_max_u > 1e-8)
  stop(sprintf("lambda_max with an unpenalised column differs from glmnet's by %.3g", rel_max_u))
ref_u <- glmnet::glmnet(Xu, d$y, family = "poisson", offset = log(d$exposure),
                        penalty.factor = c(0, 1, 1), lambda = pu$lambda / (1.5 * n),
                        standardize = FALSE, intercept = TRUE, maxit = 100000, thresh = 1e-16)
coef_u <- as.matrix(coef(ref_u))
rel_path_u <- max(abs(pu$coefficients - coef_u) / pmax(1, abs(coef_u)))
cat(sprintf("penalty.factor 0: path over %d lambdas, max relative coefficient difference %.3g\n",
            length(pu$lambda), rel_path_u))
if (rel_path_u > 1e-6)
  stop(sprintf("path with an unpenalised column differs from glmnet by %.3g", rel_path_u))
if (max(abs(pu$coefficients[c("x2", "x3u"), 1])) > 1e-10)
  stop("a lasso coefficient is not zero at lambda_max")

# A ridge on every linear term against glmnet alpha = 0, standardize = TRUE
# (#121): zuactglm's ridge multiplier is λ·weight·u², u the column's sd under
# the null fit's IRLS weights (§6.4, D19), and glmnet's is n·λ_glmnet·sd², its
# sd the population sd under the prior weights. The two sds are one where the
# null fit's IRLS weights are constant: Poisson with no offset, and Gaussian.
# glmnet's gaussian family also divides y by its sd before the fit, which
# leaves the lasso's λ in y's units but divides the ridge's by sd(y), so the
# Gaussian response is scaled to a population sd of 1 first. glmnet rescales
# penalty.factor to sum to the number of columns, so x2's weight 2 is
# penalty.factor c(1, 2, 1), whose rescaled values are 3/4 of the weights.
d$z <- 1 + d$x1 - 0.2 * d$x2 + rnorm(n)
d$z <- d$z / sqrt(mean((d$z - mean(d$z))^2))
ridge_form <- function(resp) {
  stats::as.formula(paste(resp, "~ t_linear(x1, penalty = \"ridge\") +",
                          "t_linear(x2, penalty = \"ridge\", weight = 2) +",
                          "t_linear(x3, penalty = \"ridge\")"))
}
for (case in list(list(family = "poisson", resp = "y"), list(family = "gaussian", resp = "z"))) {
  fam <- get(case$family, mode = "function")()
  fit_r <- act_fit(ridge_form(case$resp), family = fam, data = d,
                   lambda = n * lambda_g * 3 / 4)
  ref_r <- glmnet::glmnet(X, d[[case$resp]], family = case$family, alpha = 0,
                          lambda = lambda_g, penalty.factor = c(1, 2, 1),
                          standardize = TRUE, intercept = TRUE, maxit = 100000, thresh = 1e-14)
  rel_r <- max(abs(coef(fit_r) - as.vector(coef(ref_r))) /
                 pmax(1, abs(as.vector(coef(ref_r)))))
  cat(sprintf("%s ridge, glmnet lambda %.3g: max relative coefficient difference %.3g\n",
              case$family, lambda_g, rel_r))
  if (rel_r > 1e-6)
    stop(sprintf("%s ridge fit differs from glmnet by %.3g", case$family, rel_r))
}
cat("tools/compare/glmnet.R: OK\n")
