# Comparison against smurf (multi-type lasso, arXiv 1810.03136) on an
# ordered factor with a fused lasso. With scale = FALSE (D43, #85) the
# penalty is smurf's pen.weights = "eq", so the fits are compared at equal λ:
# smurf minimises -loglik / n + λ_smurf Σ|δ|, zuactglm deviance / 2 + λ Σ|δ|,
# so λ = n λ_smurf. The default fit has the §6.4 pairwise weights, which
# smurf does not offer, so its merge sequence along the path is compared
# instead: the ordered sequence of distinct groupings.

suppressWarnings(library(smurf))
library(zuactglm)

set.seed(3)
n <- 300
f <- factor(sample(letters[1:6], n, TRUE), levels = letters[1:6], ordered = TRUE)
y <- rpois(n, exp(0.1 + 0.25 * as.integer(f) + rnorm(n, 0, 0.3)))
d <- data.frame(y = y, f = f, e = runif(n, 0.5, 1))
lev <- levels(d$f)

# Grouping label: smurf references the first level (coefficient 0); zuactglm
# is told the same base so the two parameterisations align.
grp_smurf <- function(m) {
  b <- c(0, unname(coef(m)[paste0("f", lev[-1])]))
  paste(cumsum(c(1L, diff(b) != 0)), collapse = "")
}
grp_ours <- function(fit) paste(act_groups(fit)[[1]]$group, collapse = "")

lams_smurf <- exp(seq(log(5), log(0.005), length.out = 30))
lams_ours <- exp(seq(log(2000), log(0.5), length.out = 30))

# Equal λ, unscaled. smurf's proximal gradient stops on a relative change of
# epsilon and rounds its coefficients to 7 digits, so the coefficients agree
# to its precision (7e-6 at worst on 2026-12-16, checked at 5e-5), the groups
# exactly, and zuactglm's penalised objective is never above smurf's.
pen_obj <- function(b, lam) {
  eta <- b[1] + c(0, b[-1])[as.integer(d$f)] + log(d$e)
  sum(poisson()$dev.resids(d$y, exp(eta), 1)) / 2 + lam * sum(abs(diff(c(0, b[-1]))))
}
worst <- 0
for (l in lams_smurf) {
  m <- suppressWarnings(glmsmurf(y ~ p(f, pen = "flasso"), family = poisson(), data = d,
                                 offset = log(d$e), lambda = l, pen.weights = "eq",
                                 control = list(epsilon = 1e-14, maxiter = 1e6, reest = FALSE)))
  b_s <- unname(c(coef(m)[1], coef(m)[paste0("f", lev[-1])]))
  fit <- act_fit(y ~ t_fused(f, base = "a"), family = poisson(), offset = log(e), data = d,
                 lambda = n * l, scale = FALSE)
  b_o <- unname(coef(fit))
  worst <- max(worst, abs(b_s - b_o))
  if (max(abs(b_s - b_o)) > 5e-5)
    stop(sprintf("at smurf lambda %.4g the coefficients differ from smurf's by %.3g", l,
                 max(abs(b_s - b_o))))
  if (!identical(grp_smurf(m), grp_ours(fit)))
    stop(sprintf("at smurf lambda %.4g the groups differ: smurf %s, ours %s", l, grp_smurf(m),
                 grp_ours(fit)))
  if (pen_obj(b_o, n * l) > pen_obj(b_s, n * l) + 1e-9)
    stop(sprintf("at smurf lambda %.4g the penalised objective is above smurf's", l))
}
cat(sprintf("equal lambda, scale = FALSE: %d fits, max coefficient difference %.3g\n",
            length(lams_smurf), worst))

path_smurf <- unique(vapply(lams_smurf, function(l) {
  m <- suppressWarnings(glmsmurf(y ~ p(f, pen = "flasso"), family = poisson(),
                                 data = d, offset = log(d$e), lambda = l))
  grp_smurf(m)
}, character(1)))

path_ours <- unique(vapply(lams_ours, function(l) {
  fit <- act_fit(y ~ t_fused(f, base = "a"), family = poisson(),
                 offset = log(e), data = d, lambda = l)
  grp_ours(fit)
}, character(1)))

cat("smurf merge path:", paste(path_smurf, collapse = " -> "), "\n")
cat("ours  merge path:", paste(path_ours, collapse = " -> "), "\n")

if (!identical(path_smurf, path_ours))
  stop("merge path differs from smurf: ", paste(path_smurf, collapse = " -> "),
       " vs ", paste(path_ours, collapse = " -> "))
cat("merge path equals smurf's\n")

# The fused penalty is on adjacent differences, so the base is a relabelling:
# with a mid-order base (#24) the merge path must still equal smurf's.
path_mid <- unique(vapply(lams_ours, function(l) {
  fit <- act_fit(y ~ t_fused(f, base = "d"), family = poisson(),
                 offset = log(e), data = d, lambda = l)
  grp_ours(fit)
}, character(1)))
cat("ours, base d:   ", paste(path_mid, collapse = " -> "), "\n")
if (!identical(path_smurf, path_mid))
  stop("merge path with a mid-order base differs from smurf: ",
       paste(path_mid, collapse = " -> "))
cat("merge path with a mid-order base equals smurf's\n")
