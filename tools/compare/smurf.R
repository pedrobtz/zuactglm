# Comparison against smurf (multi-type lasso, arXiv 1810.03136): on an
# ordered factor with a fused lasso, the sequence of level merges along the
# lambda path must equal smurf's. λ scales differ between the packages
# (zuactglm uses the §6.4 pairwise weights), so the paths are compared as
# the ordered sequence of distinct groupings, not at equal λ values.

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
