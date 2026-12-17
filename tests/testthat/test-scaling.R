# Stage 4: §6.4 (D10) penalty scaling on a hand-computed example. Gaussian
# family, so the null-fit IRLS weights are exactly the prior weights and π
# is a plain exposure share.

test_that("per-coordinate weights equal §6.4's definition", {
  withr::local_seed(5)
  n <- 60
  d <- data.frame(
    y = rnorm(n),
    f = factor(rep(c("A", "B", "C", "D"), each = n / 4), levels = c("A", "B", "C", "D")),
    g = factor(rep(c("w", "x", "y", "z"), each = n / 4),
               levels = c("w", "x", "y", "z"), ordered = TRUE),
    x = rnorm(n),
    w = runif(n, 0.5, 1.5)
  )
  lam <- 0.7
  fit <- act_fit(y ~ t_nominal(f, penalty = "lasso") +
                   t_fused(g, penalty = "lasso") +
                   t_linear(x, penalty = "lasso"),
                 family = gaussian(), weights = w, data = d, lambda = lam)

  # Hand-computed oracle: π_j is level j's share of the (null) weights.
  pi <- tapply(d$w, d$f, sum) / sum(d$w)
  pig <- tapply(d$w, d$g, sum) / sum(d$w)
  base_f <- fit$structure[[1]]$base
  lev_f <- setdiff(levels(d$f), base_f)
  exp_nom <- as.numeric(sqrt(pi[lev_f] * (1 - pi[lev_f])))

  base_g <- fit$structure[[2]]$base
  lev_g <- setdiff(levels(d$g), base_g)
  # δ of a level is its step to the adjacent level toward the base (#24).
  pos <- match(lev_g, levels(d$g)); pb <- match(base_g, levels(d$g))
  prev <- levels(d$g)[ifelse(pos > pb, pos - 1L, pos + 1L)]
  exp_fused <- as.numeric(sqrt(pig[prev] + pig[lev_g]))

  m <- sum(d$w * d$x) / sum(d$w)
  exp_lin <- sqrt(sum(d$w * (d$x - m)^2) / sum(d$w))

  sw <- fit$scale_weights
  nms <- names(fit$coefficients)
  expect_equal(unname(sw[match(paste0("f ", lev_f), nms)]), unname(exp_nom),
               tolerance = 1e-12)
  expect_equal(unname(sw[match(paste0("g ", lev_g), nms)]), unname(exp_fused),
               tolerance = 1e-12)
  expect_equal(unname(sw[match("x", nms)]), exp_lin, tolerance = 1e-12)
  expect_equal(unname(sw[match("(Intercept)", nms)]), 1)

  # The lasso vector is lambda * weight * unit weight.
  expect_equal(unname(fit$lasso[match(paste0("f ", lev_f), nms)]),
               lam * unname(exp_nom), tolerance = 1e-12)
  expect_equal(unname(fit$lasso[match(paste0("g ", lev_g), nms)]),
               lam * unname(exp_fused), tolerance = 1e-12)
  expect_equal(unname(fit$lasso[match("x", nms)]), lam * exp_lin, tolerance = 1e-12)
})

test_that("a Poisson fit's weights are its exposure shares (#120)", {
  withr::local_seed(120)
  n <- 400
  # Unequal level sizes and exposures, so row counts and exposure differ.
  d <- data.frame(
    f = factor(sample(c("A", "B", "C", "D"), n, TRUE, c(0.5, 0.3, 0.15, 0.05))),
    g = factor(sample(c("p", "q", "r", "s"), n, TRUE, c(0.1, 0.4, 0.3, 0.2)),
               levels = c("p", "q", "r", "s"), ordered = TRUE),
    x = rnorm(n),
    exposure = runif(n, 0.05, 2)
  )
  d$y <- rpois(n, d$exposure * exp(-1 + 0.3 * (d$f == "B") + 0.2 * d$x))
  fit <- act_fit(y ~ t_nominal(f, penalty = "lasso") + t_fused(g, penalty = "lasso") +
                   t_linear(x, penalty = "lasso"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 0.5)
  # The intercept-only fit's IRLS weights under a log link are its means,
  # exposure times one rate, so π_j is level j's share of the exposure.
  pf <- c(tapply(d$exposure, d$f, sum)) / sum(d$exposure)
  pg <- c(tapply(d$exposure, d$g, sum)) / sum(d$exposure)
  lev_f <- setdiff(levels(d$f), fit$structure[[1]]$base)
  base_g <- fit$structure[[2]]$base
  lev_g <- setdiff(levels(d$g), base_g)
  pos <- match(lev_g, levels(d$g)); pb <- match(base_g, levels(d$g))
  prev <- levels(d$g)[ifelse(pos > pb, pos - 1L, pos + 1L)]
  m <- sum(d$exposure * d$x) / sum(d$exposure)
  sw <- fit$scale_weights; nms <- names(fit$coefficients)
  expect_equal(unname(sw[match(paste0("f ", lev_f), nms)]),
               unname(sqrt(pf[lev_f] * (1 - pf[lev_f]))), tolerance = 1e-12)
  expect_equal(unname(sw[match(paste0("g ", lev_g), nms)]),
               unname(sqrt(pg[prev] + pg[lev_g])), tolerance = 1e-12)
  expect_equal(unname(sw[match("x", nms)]),
               sqrt(sum(d$exposure * (d$x - m)^2) / sum(d$exposure)), tolerance = 1e-12)
  # Row shares, which weights from the rows rather than the null fit give,
  # are not the exposure shares here.
  rf <- as.numeric(table(d$f)[lev_f]) / n
  expect_gt(max(abs(sqrt(rf * (1 - rf)) - sqrt(pf[lev_f] * (1 - pf[lev_f])))), 1e-3)
})

test_that("the weights come from the intercept-only fit at its optimum (#64)", {
  withr::local_seed(64)
  n <- 600
  # A binomial fit with an offset: its null IRLS weights mu (1 - mu) change
  # with the intercept row by row, so the shares do too, unlike a log link's.
  d <- data.frame(f = factor(sample(c("A", "B", "C"), n, TRUE, c(0.5, 0.3, 0.2))),
                  o = rnorm(n, 0, 1.5))
  d$y <- rbinom(n, 1, stats::plogis(-0.5 + d$o + 0.4 * (d$f == "B")))
  fit <- act_fit(y ~ t_nominal(f, penalty = "lasso"), family = binomial(), offset = o,
                 data = d, lambda = 0.01)
  # The intercept solves sum(y - plogis(a + o)) = 0, found by bisection to
  # the last bit; its weights are mu (1 - mu).
  score <- function(a) sum(d$y - stats::plogis(a + d$o))
  lo <- -10; hi <- 10
  repeat {
    mid <- (lo + hi) / 2
    if (mid == lo || mid == hi) break
    if (score(mid) > 0) lo <- mid else hi <- mid
  }
  mu <- stats::plogis(mid + d$o)
  w <- mu * (1 - mu)
  pi <- c(tapply(w, d$f, sum)) / sum(w)
  lev <- setdiff(levels(d$f), fit$structure[[1]]$base)
  expect_equal(unname(fit$scale_weights[match(paste0("f ", lev), names(coef(fit)))]),
               unname(sqrt(pi[lev] * (1 - pi[lev]))), tolerance = 1e-12)
})

test_that("weights are computed once and do not depend on lambda", {
  withr::local_seed(5)
  n <- 60
  d <- data.frame(
    y = rnorm(n),
    f = factor(rep(c("A", "B", "C", "D"), each = n / 4), levels = c("A", "B", "C", "D")),
    w = runif(n, 0.5, 1.5)
  )
  f1 <- act_fit(y ~ t_nominal(f, penalty = "lasso"), family = gaussian(),
                weights = w, data = d, lambda = 0.1)
  f2 <- act_fit(y ~ t_nominal(f, penalty = "lasso"), family = gaussian(),
                weights = w, data = d, lambda = 3)
  expect_equal(f1$scale_weights, f2$scale_weights)
})

test_that("a Gaussian ridge fit is the closed form with multipliers λ·weight·u² (#121)", {
  # Every non-spline ridge penalises the standardised coefficient β·u, so its
  # multiplier is λ·weight·u², the lasso's scaling squared (§6.4, D19): a
  # linear u is the column's weighted sd, a nominal level's or interaction
  # cell's u² is π(1 − π), as glmnet's standardize = TRUE gives a 0/1 column.
  withr::local_seed(121)
  n <- 400L
  d <- data.frame(x1 = rnorm(n, 2, 3), x2 = runif(n),
                  f = factor(sample(c("A", "B", "C", "D"), n, TRUE, prob = c(.5, .25, .15, .1))),
                  a = factor(sample(c("p", "q"), n, TRUE)), b = factor(sample(c("r", "s"), n, TRUE)),
                  w = runif(n, 0.5, 2))
  d$y <- 1 + 0.4 * d$x1 - d$x2 + c(A = 0, B = 0.5, C = -0.3, D = 1)[as.character(d$f)] +
    rnorm(n)
  lam <- 40
  fit <- act_fit(y ~ t_linear(x1, penalty = "ridge", weight = 2.5) +
                   t_linear(x2, penalty = "ridge") + t_nominal(f, penalty = "ridge", weight = 0.5) +
                   t_inter(a, b, penalty = "ridge"),
                 family = gaussian(), weights = w, data = d, lambda = lam)
  # Hand-built design: the gaussian null fit's IRLS weights are the prior
  # weights, so π is a share of them and u the prior-weighted sd.
  wsd <- function(v) sqrt(sum(d$w * (v - sum(d$w * v) / sum(d$w))^2) / sum(d$w))
  share <- function(ind) sum(d$w[ind]) / sum(d$w)
  base_f <- fit$structure[[3]]$base
  lev_f <- setdiff(levels(d$f), base_f)
  st <- fit$structure[[4]]
  cell <- d$a == setdiff(levels(d$a), st$base_f) & d$b == setdiff(levels(d$b), st$base_g)
  X <- cbind(1, d$x1, d$x2, sapply(lev_f, function(l) as.numeric(d$f == l)), as.numeric(cell))
  pi_f <- vapply(lev_f, function(l) share(d$f == l), 1)
  mult <- c(0, 2.5 * wsd(d$x1)^2, wsd(d$x2)^2, 0.5 * pi_f * (1 - pi_f),
            share(cell) * (1 - share(cell)))
  expect_equal(unname(fit$ridge), lam * unname(mult), tolerance = 1e-12)
  W <- diag(d$w)
  beta <- solve(crossprod(X, W %*% X) + diag(lam * mult), crossprod(X, W %*% d$y))
  expect_equal(unname(coef(fit)), as.vector(beta), tolerance = 1e-10)
  expect_kkt(fit)
})

test_that("scale = FALSE is the scaled fit with each term's weight divided by its u (#85)", {
  # Unit weights (D43): the lasso multiplier is λ·weight with no u, so a
  # scaled fit whose linear terms carry weight 1/u is the same fit.
  d <- path_fixture()
  d$x2 <- 5 * d$x2
  sw <- act_fit(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
                  t_linear(x3, penalty = "lasso"), family = poisson(), offset = log(exposure),
                data = d, lambda = 1)$scale_weights
  scaled <- function(lambda, ...) {
    act_fit(y ~ t_linear(x1, penalty = "lasso", weight = 1 / sw[2]) +
              t_linear(x2, penalty = "lasso", weight = 1 / sw[3]) +
              t_linear(x3, penalty = "lasso", weight = 1 / sw[4]),
            family = poisson(), offset = log(exposure), data = d, lambda = lambda, ...)
  }
  unit <- function(lambda, ...) {
    act_fit(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
              t_linear(x3, penalty = "lasso"),
            family = poisson(), offset = log(exposure), data = d, lambda = lambda,
            scale = FALSE, ...)
  }
  for (lam in c(2, 10, 40)) {
    u <- unit(lam)
    expect_equal(unname(coef(u)), unname(coef(scaled(lam))), tolerance = 1e-10,
                 label = sprintf("lambda %g", lam))
    expect_kkt(u)
  }
  # Some coefficient is zero at one λ and not at another, so the check
  # sees the penalty, not only the unpenalised fit.
  expect_true(any(coef(unit(40))[-1] == 0) && all(coef(unit(2))[-1] != 0))
  pu <- unit("path", nlambda = 6L)
  ps <- scaled("path", nlambda = 6L)
  expect_equal(act_path(pu)$lambda, act_path(ps)$lambda, tolerance = 1e-10)
  expect_equal(unname(act_path(pu)$coefficients), unname(act_path(ps)$coefficients),
               tolerance = 1e-10)
  expect_identical(pu$scale_weights, rep(1, 4L))
  expect_false(pu$scale)
  expect_true(ps$scale)
})

test_that("with scale = FALSE every multiplier is λ·weight and λ_max is max |g_j| / weight_j (#85)", {
  withr::local_seed(85)
  n <- 1500L
  d <- data.frame(f = factor(sample(letters[1:4], n, TRUE)),
                  o = factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"),
                             ordered = TRUE),
                  x = rnorm(n, 0, 4), z = runif(n), s = runif(n, 0, 10),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, d$exposure * exp(-1 + 0.2 * as.integer(d$f) + 0.1 * d$x -
                                     0.3 * as.integer(d$o) + 0.2 * sin(d$s)))
  form <- y ~ t_nominal(f, penalty = "lasso", weight = 0.5) +
    t_fused(o, weight = 2, base = "lo") + t_linear(x, penalty = "lasso", weight = 1.5) +
    t_linear(z, penalty = "ridge", weight = 3) + t_spline(s, df = 6, weight = 1.5)
  lam <- 7
  fit <- act_fit(form, poisson(), data = d, offset = log(exposure), lambda = lam, scale = FALSE)
  nm <- names(coef(fit))
  v_lasso <- ifelse(startsWith(nm, "f "), 0.5, ifelse(startsWith(nm, "o "), 2,
                                                       ifelse(nm == "x", 1.5, 0)))
  v_ridge <- ifelse(nm == "z", 3, 0)
  expect_identical(fit$lasso, lam * v_lasso)
  expect_identical(fit$ridge, lam * v_ridge)
  expect_identical(fit$scale_weights, rep(1, length(nm)))
  # The spline ridge is λ·weight·‖Dβ‖², D the second differences of the full
  # coefficient vector with its first entry 0 (D30).
  D <- diff(diag(6), differences = 2L)[, -1L]
  sp <- startsWith(nm, "s[")
  expect_equal(fit$quad[sp, sp], lam * 1.5 * crossprod(D), tolerance = 1e-15)
  expect_true(all(fit$quad[!sp, ] == 0))
  expect_kkt(fit)

  # λ_max from glm()'s null fit: the deviance gradient X'(y − μ) over the
  # lasso coordinates, divided by the term weights, in the δ basis for the
  # fused steps (with base lo, δ_j's gradient is the tail sum of the levels').
  lasso_form <- y ~ t_nominal(f, penalty = "lasso", weight = 0.5) +
    t_fused(o, weight = 2, base = "lo") + t_linear(x, penalty = "lasso", weight = 1.5)
  p <- act_fit(lasso_form, poisson(), data = d, offset = log(exposure), lambda = "path",
               nlambda = 4L, scale = FALSE)
  g0 <- glm_tight(y ~ 1, family = poisson(), offset = log(exposure), data = d)
  r0 <- d$y - fitted(g0)
  base_f <- p$structure[[1]]$base
  g_f <- vapply(setdiff(levels(d$f), base_f), function(l) sum(r0[d$f == l]), 1)
  g_o <- rev(cumsum(rev(vapply(c("mid", "hi"), function(l) sum(r0[d$o == l]), 1))))
  g_x <- sum(d$x * r0)
  lam_max <- max(abs(g_f) / 0.5, abs(g_o) / 2, abs(g_x) / 1.5)
  expect_equal(act_path(p)$lambda[1], lam_max, tolerance = 1e-8)
  # At the boundary the soft threshold leaves round-off, ~1e-16.
  expect_true(all(abs(act_path(p)$coefficients[-1, 1]) <= 1e-12))
  expect_kkt(p)
})

test_that("a Gaussian fit with scale = FALSE is the closed form with multipliers λ·weight (#85)", {
  withr::local_seed(851)
  n <- 400L
  d <- data.frame(x1 = rnorm(n, 2, 3), s = runif(n, 0, 5),
                  f = factor(sample(c("A", "B", "C"), n, TRUE, prob = c(.6, .3, .1))),
                  w = runif(n, 0.5, 2))
  d$y <- 1 + 0.4 * d$x1 + sin(d$s) + c(A = 0, B = 0.5, C = -0.3)[as.character(d$f)] + rnorm(n)
  lam <- 25
  fit <- act_fit(y ~ t_linear(x1, penalty = "ridge", weight = 2) +
                   t_nominal(f, penalty = "ridge", weight = 0.5) + t_spline(s, df = 7, weight = 1.5),
                 family = gaussian(), weights = w, data = d, lambda = lam, scale = FALSE)
  base_f <- fit$structure[[2]]$base
  lev_f <- setdiff(levels(d$f), base_f)
  B <- splines::splineDesign(fit$structure[[3]]$knots, d$s, 4L)[, -1L]
  X <- cbind(1, d$x1, sapply(lev_f, function(l) as.numeric(d$f == l)), B)
  D <- diff(diag(7), differences = 2L)[, -1L]
  P <- diag(c(0, 2, rep(0.5, length(lev_f)), rep(0, 6)))
  P[-(1:(2 + length(lev_f))), -(1:(2 + length(lev_f)))] <- 1.5 * crossprod(D)
  beta <- solve(crossprod(X, d$w * X) + lam * P, crossprod(X, d$w * d$y))
  expect_equal(unname(coef(fit)), as.vector(beta), tolerance = 1e-10)
  expect_kkt(fit)
})

test_that("cross-validation with scale = FALSE equals fits on each training fold (#85)", {
  # Unit weights depend on no data, so a fold's own fit is the oracle with
  # no weights carried over from the full data.
  d <- cv_fixture()
  form <- y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso") +
    t_linear(x3, penalty = "lasso")
  k <- 4L; nlam <- 6L
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = g, k = k, nlambda = nlam, scale = FALSE)
  folds <- act_folds(d$g, k)
  dev_mat <- matrix(0, nlam, k)
  for (f in seq_len(k)) {
    tr <- d[folds != f, ]; va <- d[folds == f, ]
    for (i in seq_len(nlam)) {
      ff <- act_fit(form, family = poisson(), offset = log(exposure), data = tr,
                    lambda = fit$path$lambda[i], scale = FALSE)
      mu <- predict(ff, va, type = "response") * va$exposure
      dev_mat[i, f] <- sum(poisson()$dev.resids(va$y, mu, rep(1, nrow(va))))
    }
  }
  expect_equal(unname(as.matrix(fit$cv$fold)), dev_mat, tolerance = 1e-6)
  expect_identical(fit$scale_weights, rep(1, 4L))
})

test_that("scale must be TRUE or FALSE (#85)", {
  d <- path_fixture(100L)
  for (bad in list(NA, NA_integer_, 1, 0L, "TRUE", c(TRUE, FALSE), logical(0), NULL, list(TRUE))) {
    expect_error(act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d,
                         lambda = 1, scale = bad),
                 class = "zuactglm_error_data", label = deparse(bad))
    expect_snapshot(act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d,
                            lambda = 1, scale = bad), error = TRUE)
  }
  expect_true(act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1)$scale)
})

test_that("matrix data is refused with a pointer to as.data.frame() (#85)", {
  # A numeric matrix cannot hold the factors every term but t_linear() and
  # t_spline() needs; the data-frame fit is the same model (D43).
  d <- path_fixture(100L)
  m <- as.matrix(d)
  expect_error(act_fit(y ~ t_linear(x1), poisson(), data = m), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_linear(x1), poisson(), data = m), error = TRUE)
  expect_identical(coef(act_fit(y ~ t_linear(x1), poisson(), data = as.data.frame(m))),
                   coef(act_fit(y ~ t_linear(x1), poisson(), data = d)))
})
