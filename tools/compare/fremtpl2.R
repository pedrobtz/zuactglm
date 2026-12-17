# The README case study's frequency model on freMTPL2 (design §9, §11), run
# by .github/workflows/compare.yaml (never by the package's tests). Checks:
#   1. the penalised fit meets its Karush-Kuhn-Tucker conditions, recomputed
#      here from the stored inner system;
#   2. its unpenalised refit equals stats::glm() on the selected grouping;
#   3. the traditional model with hand bands equals stats::glm().
# Any mismatch stops the script, so the job goes red.

library(zuactglm)
source(file.path("tools", "fremtpl2-data.R"))

raw <- fremtpl2_load()
d <- fremtpl2_prepare(raw$freq)
# The README's training rows: its holdout is drawn by a key of its own, so
# that it is not one of the cross-validation folds of IDpol (D39).
train <- d[act_folds(paste("holdout", d$IDpol), k = 5) != 1, ]

# The λ the README's five-fold cross-validation chose on the same training
# rows (README.Rmd, chunk "frequency"), as printed there.
lambda <- 34.59886
fit <- act_fit(fremtpl2_formula, family = poisson(), offset = log(Exposure),
               data = train, lambda = lambda)

# 1. KKT, written out here rather than shared with the tests: the smooth
# gradient H c - g plus the ridge term must lie in the lasso subdifferential
# plus the normal cone of the bounds, per solver coordinate c. Each
# violation is relative to the size of the terms that cancel in it,
# |(H c)_j| + |g_j| + lasso_j: on 540 000 rows those are of order 1e4, so an
# absolute tolerance would ask for more digits than the doubles hold.
kkt_violation <- function(fit) {
  c <- if (is.null(fit$map)) fit$coefficients else as.vector(solve(fit$map, fit$coefficients))
  # The fit stores level coefficients β = M c; recovering c by solve()
  # leaves round-off where the solver had c exactly at zero or at a bound
  # (seen as 1e-17 on Linux), which would read as an interior coordinate.
  # Snap those to the value the solver held.
  eps <- 1e-10 * max(1, abs(c))
  c[abs(c) <= eps] <- 0
  at_lo <- is.finite(fit$lower) & abs(c - fit$lower) <= eps
  at_hi <- is.finite(fit$upper) & abs(c - fit$upper) <= eps
  c[at_lo] <- fit$lower[at_lo]
  c[at_hi] <- fit$upper[at_hi]
  H <- fit$hessian
  if (!is.null(fit$quad)) H <- H + fit$quad
  Hc <- as.vector(H %*% c)
  s <- Hc - fit$rhs + fit$ridge * c
  la <- fit$lasso
  viol <- vapply(seq_along(c), function(j) {
    b <- c[j]
    if (b > fit$lower[j] && b < fit$upper[j]) {
      if (b == 0) max(0, abs(s[j]) - la[j]) else abs(s[j] + la[j] * sign(b))
    } else if (b >= fit$upper[j]) {
      if (b == 0) max(0, s[j] - la[j]) else max(0, s[j] + la[j] * sign(b))
    } else {
      if (b == 0) max(0, -la[j] - s[j]) else max(0, -(s[j] + la[j] * sign(b)))
    }
  }, numeric(1))
  max(viol / (1 + abs(Hc) + abs(fit$rhs) + la))
}
viol <- kkt_violation(fit)
# The stored residual is absolute, and the gradient here is a sum over
# 540 000 rows, so it is compared relative to the largest gradient entry.
stored <- fit$kkt / (1 + max(abs(fit$rhs)))
cat(sprintf("KKT: max relative violation %.3g recomputed, %.3g stored (%.3g absolute)\n",
            viol, stored, fit$kkt))
if (!(viol <= 1e-8) || !(stored <= 1e-8))
  stop(sprintf("the case study fit violates its KKT conditions (%.3g recomputed, %.3g stored)",
               viol, stored))

# 2. The refit against glm() on the selected grouping: collapsed fused terms
# and lasso-merged nominal terms through their level maps, the spline on the
# refit's own knots (the first column dropped, as the package does).
rf <- act_refit(fit)
f2 <- rf$fit
cols <- list()
for (i in seq_along(f2$terms)) {
  tm <- f2$terms[[i]]
  st <- f2$structure[[i]]
  name <- paste0("x", i)
  if (tm$kind == "nominal") {
    v <- as.character(eval(tm$f, train))
    cols[[name]] <- if (is.null(tm$map)) factor(v) else factor(tm$map[v], levels = tm$map_levels)
  } else if (tm$kind == "fused") {
    # A monotone fused term stays fused on its groups in the refit (D38,
    # #78): glm() fits the groups, those its bound ties merged into one, as
    # tests/testthat/test-refit.R's oracle does.
    v <- as.character(eval(tm$f, train))
    g <- if (is.null(tm$map)) v else unname(tm$map[v])
    lev <- if (is.null(tm$map)) st$levels else tm$map_levels
    lab <- paste(deparse(tm$f), collapse = " ")
    b <- vapply(lev, function(l) if (l == st$base) 0 else f2$coefficients[[paste0(lab, " ", l)]], 0)
    run <- cumsum(c(TRUE, abs(diff(b)) > 1e-10))
    cols[[name]] <- factor(run[match(g, lev)])
  } else if (tm$kind == "spline") {
    cols[[name]] <- splines::splineDesign(st$knots, eval(tm$x, train), st$ord,
                                          outer.ok = TRUE)[, -1L, drop = FALSE]
  } else if (tm$kind == "linear") {
    cols[[name]] <- as.double(eval(tm$x, train))
  } else {
    stop("unexpected term kind in the refit: ", tm$kind)
  }
}
gd <- data.frame(y = train$ClaimNb, off = log(train$Exposure))
for (nm in names(cols)) gd[[nm]] <- cols[[nm]]
ref <- glm(stats::reformulate(names(cols), "y"), family = poisson(), offset = off,
           data = gd, control = glm.control(epsilon = 1e-12, maxit = 100))
eta <- predict(f2, train)
eta_ref <- ref$linear.predictors - gd$off
rel_eta <- max(abs(eta - eta_ref) / pmax(1, abs(eta_ref)))
rel_dev <- abs(f2$deviance - ref$deviance) / (0.1 + abs(ref$deviance))
cat(sprintf("refit vs glm(): %d coefficients, %d in glm; deviance %.6f vs %.6f (rel %.3g); max rel link %.3g\n",
            length(f2$coefficients), sum(!is.na(coef(ref))), f2$deviance, ref$deviance,
            rel_dev, rel_eta))
if (length(f2$coefficients) != sum(!is.na(coef(ref))) || rel_dev > 1e-8 || rel_eta > 1e-6)
  stop("the case study refit differs from glm() on the selected grouping")

# 3. The traditional model: hand bands, no penalty, equals glm().
hand <- act_fit(fremtpl2_hand_formula, family = poisson(), offset = log(Exposure),
                data = train)
ref_hand <- glm(ClaimNb ~ AgeBand + VehAgeBand + BonusMalus + Region + factor(Area, ordered = FALSE) +
                  PowerBand + VehBrand + VehGas + LogDensity,
                family = poisson(), offset = log(Exposure), data = train,
                control = glm.control(epsilon = 1e-12, maxit = 100))
rel_eta_h <- max(abs(predict(hand, train) - (ref_hand$linear.predictors - log(train$Exposure))) /
                   pmax(1, abs(ref_hand$linear.predictors - log(train$Exposure))))
rel_dev_h <- abs(hand$deviance - ref_hand$deviance) / (0.1 + abs(ref_hand$deviance))
cat(sprintf("hand bands vs glm(): deviance %.6f vs %.6f (rel %.3g); max rel link %.3g\n",
            hand$deviance, ref_hand$deviance, rel_dev_h, rel_eta_h))
if (rel_dev_h > 1e-8 || rel_eta_h > 1e-6)
  stop("the hand-banded model differs from glm()")

cat("tools/compare/fremtpl2.R: OK\n")
