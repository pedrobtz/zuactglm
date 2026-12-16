# Stage 4: §6.4 (D10) penalty scaling on a hand-computed example. Gaussian
# family, so the null-fit IRLS weights are exactly the prior weights and π
# is a plain exposure share.

test_that("per-coordinate weights equal §6.4's definition", {
  set.seed(5)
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

test_that("weights are computed once and do not depend on lambda", {
  set.seed(5)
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
