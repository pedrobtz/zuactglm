test_that("a missing factor value becomes a (missing) level", {
  d <- fit_fixture(200L, 5L)
  d$a[c(1, 5)] <- NA
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = gaussian(), data = d)
  expect_true("(missing)" %in% fit$structure[[1]]$levels)
  expect_equal(fit$dropped, 0L)
  # Equal to glm with the level made explicit.
  d2 <- d; d2$a <- addNA(d2$a)
  g <- glm_tight(y ~ a + x, family = gaussian(), data = d2)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
})

test_that("a numeric NA is an error without na = \"level\"", {
  d <- fit_fixture(100L, 6L)
  d$x[1] <- NA
  expect_error(act_fit(y ~ t_linear(x), data = d),
               class = "zuactglm_error_data")
  fit <- act_fit(y ~ t_linear(x, na = "level"), data = d)
  expect_equal(length(coef(fit)), 3L) # intercept, x, x(missing)
  expect_equal(fit$dropped, 0L)
})

# Missing values in a factor keep its declared levels, their order and its
# ordered class, with (missing) appended last (#41, D28).

test_that("a missing value keeps the declared levels, their order and empty levels (#41)", {
  withr::local_seed(1)
  lev <- c("9", "10", "11", "12")
  f <- factor(sample(lev[1:3], 200, TRUE), levels = lev, ordered = TRUE)
  f[1:5] <- NA
  d <- data.frame(f = f, y = rpois(200, 1))
  fit <- act_fit(y ~ t_fused(f), family = poisson(), data = d)
  expect_identical(fit$structure[[1]]$levels, c(lev, "(missing)"))
  expect_identical(fit$empty_levels, list(f = "12"))
  # The empty band at the end of the order joins its only neighbour, 11.
  nd <- data.frame(f = factor(c("12", "11"), levels = lev, ordered = TRUE))
  p <- predict(fit, nd)
  expect_identical(p[1], p[2])
  # Oracle: glm() on the factor in declared order plus a (missing) level,
  # with the empty band priced as 11.
  d$g <- as.character(d$f)
  d$g[is.na(d$g)] <- "(missing)"
  d$g <- factor(d$g, levels = c(lev[1:3], "(missing)"))
  g <- glm_tight(y ~ g, family = poisson(), data = d)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  expect_equal(unname(p[1]), unname(predict(g, data.frame(g = factor("11", levels = levels(d$g))))),
               tolerance = 1e-8)
})

test_that("a nominal or interaction term with a missing value keeps its declared order (#41)", {
  withr::local_seed(411)
  n <- 600L
  d <- data.frame(a = factor(sample(c("z", "m", "a"), n, TRUE), levels = c("z", "m", "a", "q")),
                  b = factor(sample(c("v", "u"), n, TRUE), levels = c("v", "u")),
                  x = rnorm(n))
  d$a[1:20] <- NA
  d$y <- rpois(n, exp(0.2 * d$x))
  fit <- act_fit(y ~ t_nominal(a) + t_inter(a, b) + t_linear(x), family = poisson(), data = d)
  expect_identical(fit$structure[[1]]$levels, c("z", "m", "a", "q", "(missing)"))
  expect_identical(fit$structure[[2]]$levels_f, c("z", "m", "a", "q", "(missing)"))
  expect_identical(fit$empty_levels$a, "q")
  # Oracle: glm() on the indicators of a's levels and of the cells of the
  # non-base levels of a and b.
  st <- fit$structure[[2]]
  a <- ifelse(is.na(d$a), "(missing)", as.character(d$a))
  X <- outer(a, setdiff(c("z", "m", "a", "(missing)"), fit$structure[[1]]$base), "==") + 0
  for (la in setdiff(c("z", "m", "a", "(missing)"), st$base_f))
    for (lb in setdiff(st$levels_g, st$base_g))
      X <- cbind(X, (a == la & as.character(d$b) == lb) + 0)
  g <- glm_tight(d$y ~ X + d$x, family = poisson())
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
})

test_that("(missing) is never the default base, and is refused as a fused base (#41)", {
  withr::local_seed(412)
  n <- 400L
  f <- factor(sample(c("a", "b", "c"), n, TRUE), levels = c("a", "b", "c"), ordered = TRUE)
  f[1:250] <- NA # (missing) is the most exposed level
  d <- data.frame(f = f, g = factor(f, ordered = FALSE), y = rpois(n, 1))
  fused <- act_fit(y ~ t_fused(f), family = poisson(), data = d)
  nominal <- act_fit(y ~ t_nominal(g), family = poisson(), data = d)
  most <- names(which.max(table(d$f))) # the most exposed level with a value
  expect_identical(fused$structure[[1]]$base, most)
  expect_identical(nominal$structure[[1]]$base, most)
  expect_error(act_fit(y ~ t_fused(f, base = "(missing)"), family = poisson(), data = d),
               class = "zuactglm_error_data")
  # In a nominal term (missing) is an ordinary level and may be the base.
  nb <- act_fit(y ~ t_nominal(g, base = "(missing)"), family = poisson(), data = d)
  expect_identical(nb$structure[[1]]$base, "(missing)")
  expect_equal(nb$deviance, nominal$deviance, tolerance = 1e-10)
})

test_that("an unpenalised fused fit with a missing value equals glm() (#41)", {
  d <- missing_fixture(miss = 0.4)
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d)
  st <- fit$structure[[1]]
  expect_identical(st$levels, c("9", "10", "11", "12", "13", "(missing)"))
  expect_identical(st$base, "11")
  d$g <- relevel(factor(ifelse(is.na(d$f), "(missing)", as.character(d$f)),
                        levels = st$levels), ref = "11")
  g <- glm_tight(y ~ g, family = poisson(), offset = log(exposure), data = d)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-8)
})

test_that("a penalised fused fit keeps (missing) off the chain, an edge to the base (#41)", {
  # (missing) behaves like band 9, the first band of the string sort's chain.
  d <- missing_fixture(miss = 0.6)
  lambda <- 10
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d,
                 lambda = lambda)
  expect_kkt(fit)
  expect_missing_optimum(fit, d, lambda)
  # The weight of γ is √(π(missing) + π(base)), the exposure shares.
  f <- ifelse(is.na(d$f), "(missing)", as.character(d$f))
  pi <- tapply(d$exposure, f, sum) / sum(d$exposure)
  expect_equal(fit$scale_weights[[length(fit$scale_weights)]],
               sqrt(pi[["(missing)"]] + pi[["11"]]), tolerance = 1e-12)
  tab <- act_groups(fit)[[1]]
  expect_identical(tab$level, c("9", "10", "11", "12", "13", "(missing)"))
  chain <- tab[tab$level != "(missing)", ]
  expect_true(groups_contiguous(chain, chain$level))
  expect_lt(length(unique(chain$group)), 5L) # the lasso merged bands
  # γ survives: (missing) is its own group, unlike any band's.
  expect_false(tab$group[tab$level == "(missing)"] %in% chain$group)
  expect_identical(tab$type[tab$level == "(missing)"], "free")
})

test_that("(missing) with γ = 0 is in the base's group through refit and tariff (#41)", {
  d <- missing_fixture(miss = 0)
  lambda <- 20
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d,
                 lambda = lambda)
  expect_kkt(fit)
  expect_missing_optimum(fit, d, lambda)
  expect_identical(fit$coefficients[["f (missing)"]], 0)
  tab <- act_groups(fit)[[1]]
  base_grp <- tab$group[tab$level == "11"]
  expect_identical(tab$group[tab$level == "(missing)"], base_grp)
  expect_identical(tab$type[tab$level == "(missing)"], "lasso")
  chain <- tab[tab$level != "(missing)", ]
  expect_true(groups_contiguous(chain, chain$level))
  expect_gt(length(unique(chain$group)), 1L)
  # Oracle: glm() on the groups, (missing) in the base's group.
  r <- act_refit(fit)
  f <- ifelse(is.na(d$f), "(missing)", as.character(d$f))
  d$grp <- relevel(factor(tab$group[match(f, tab$level)]), ref = as.character(base_grp))
  gm <- glm_tight(y ~ grp, family = poisson(), offset = log(exposure), data = d)
  expect_equal(r$fit$deviance, gm$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(r$fit, d)), unname(gm$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  rel <- act_relativities(fit, "f")
  expect_identical(rel$level, tab$level)
  expect_true(rel$merged_with_base[rel$level == "(missing)"])
  expect_identical(rel$relativity[rel$level == "(missing)"], 1)
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit, dir)
  tf <- utils::read.csv(file.path(dir, "tariff_1_f.csv"))
  expect_identical(tf$level, tab$level)
  base <- utils::read.csv(file.path(dir, "base_rate.csv"))$base_rate
  expect_equal(base * tf$relativity[match(f, tf$level)],
               unname(fitted(gm)) / d$exposure, tolerance = 1e-8)
})

test_that("a monotone fused term puts no bound on γ (#41)", {
  # The bands rise in declared order; a missing value has a low rate.
  d <- missing_fixture(miss = -0.8, eff = c("9" = -0.4, "10" = -0.2, "11" = 0, "12" = 0.2,
                                             "13" = 0.4))
  fit <- act_fit(y ~ t_fused(f, monotone = "increasing"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 0.5)
  expect_kkt(fit)
  expect_missing_optimum(fit, d, 0.5)
  k <- length(fit$coefficients)
  expect_identical(c(fit$lower[k], fit$upper[k]), c(-Inf, Inf))
  expect_lt(fit$coefficients[["f (missing)"]], -0.3) # below the base, against the order
  expect_identical(zuactglm:::act_fused_below_base(c("a", "b", "c", "(missing)"), "b"),
                   c(TRUE, FALSE, NA))
  tab <- act_groups(fit)[[1]]
  expect_identical(tab$type[tab$level == "(missing)"], "free")
  dec <- act_fit(y ~ t_fused(f, monotone = "decreasing"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 0.5)
  expect_kkt(dec)
  expect_lt(dec$coefficients[["f (missing)"]], -0.3)
})

test_that("without a missing value in the fit, predict() refuses one, naming the term (#41)", {
  d <- missing_fixture()
  d <- d[!is.na(d$f), ]
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d)
  expect_false("(missing)" %in% fit$structure[[1]]$levels)
  nd <- data.frame(f = factor(NA, levels = levels(d$f), ordered = TRUE), exposure = 1)
  expect_error(predict(fit, nd), class = "zuactglm_error_data")
  expect_snapshot(predict(fit, nd), error = TRUE)
  # With missing values in the fit, an NA in newdata prices as (missing).
  d2 <- missing_fixture(miss = 0.4)
  fit2 <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d2)
  expect_identical(unname(predict(fit2, nd)), fit2$coefficients[["(Intercept)"]] +
                     fit2$coefficients[["f (missing)"]])
})

test_that("a (missing) level whose rows are all dropped joins the base (#41)", {
  d <- missing_fixture(miss = 0.4)
  d$w <- ifelse(is.na(d$f), 0, 1)
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), weights = w,
                 data = d, lambda = 1)
  expect_identical(fit$empty_levels, list(f = "(missing)"))
  ref <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure),
                 data = d[!is.na(d$f), ], lambda = 1)
  expect_identical(unname(coef(fit)), unname(coef(ref)))
  tab <- act_groups(fit)[[1]]
  expect_identical(tab$group[tab$level == "(missing)"], tab$group[tab$level == "11"])
  expect_identical(tab$type[tab$level == "(missing)"], "empty")
  nd <- data.frame(f = factor(c(NA, "11"), levels = levels(d$f), ordered = TRUE), exposure = 1)
  p <- predict(fit, nd)
  expect_identical(p[1], p[2])
})

test_that("a streamed fit with missing values is bit-identical to in-memory (#41)", {
  d <- missing_fixture(miss = 0.6)
  form <- y ~ t_fused(f)
  f_mem <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 3)
  f_str <- act_fit(form, family = poisson(), offset = log(exposure), data = stream_of(d),
                   lambda = 3)
  expect_identical(coef(f_str), coef(f_mem))
  expect_identical(f_str$structure, f_mem$structure)
  expect_identical(act_refit(f_str)$coefficients, act_refit(f_mem)$coefficients)
  dir_mem <- file.path(withr::local_tempdir(), "tariff_mem")
  dir_str <- file.path(withr::local_tempdir(), "tariff_str")
  act_tariff(f_mem, dir_mem)
  act_tariff(f_str, dir_str)
  for (fl in list.files(dir_mem)) {
    a <- file.path(dir_mem, fl)
    b <- file.path(dir_str, fl)
    expect_identical(readBin(b, "raw", file.size(b)), readBin(a, "raw", file.size(a)))
  }
})

test_that("a CV fold whose training rows have no missing value pins γ = 0 (#41)", {
  withr::local_seed(413)
  n <- 900L
  d <- data.frame(pol = paste0("p", sample(1:60, n, TRUE)), exposure = stats::runif(n, 0.5, 1))
  d$f <- factor(sample(c("a", "b", "c", "d"), n, TRUE, prob = c(.2, .4, .2, .2)),
                levels = c("a", "b", "c", "d"), ordered = TRUE)
  d$f[d$pol == "p9"] <- NA # one policy, so one training fold has no NA
  lp <- ifelse(is.na(d$f), -0.5, 0.3 * as.integer(d$f))
  d$y <- stats::rpois(n, 0.4 * d$exposure * exp(lp))
  form <- y ~ t_fused(f)
  k <- 4L
  nlam <- 4L
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = pol, k = k, nlambda = nlam)
  expect_identical(fit$structure[[1]]$base, "b")
  folds <- act_folds(d$pol, k)
  # Oracle: each fold refitted on its training rows alone, with the full
  # data's §6.4 weights (γ's left out where the training rows have no NA),
  # its validation rows scored at the base when the fold has no (missing).
  terms <- zuactglm:::act_parse_terms(form, environment())
  nms <- names(fit$coefficients)
  dev_mat <- matrix(0, nlam, k)
  pinned <- 0L
  for (fo in seq_len(k)) {
    tr <- which(folds != fo)
    va <- which(folds == fo)
    none <- !anyNA(d$f[tr])
    pinned <- pinned + none
    uw <- fit$scale_weights[!(none & nms == "f (missing)")]
    dva <- d[va, ]
    if (none) dva$f[is.na(dva$f)] <- "b"
    for (i in seq_len(nlam)) {
      ff <- zuactglm:::act_engine(terms, poisson(), d$y[tr], d[tr, ], log(d$exposure[tr]),
                                   rep(1, length(tr)), environment(),
                                   lambda = fit$path$lambda[i], max_coef = 4000, maxit = 50,
                                   tol = 1e-12, inner_maxit = 100000L, inner_tol = 1e-12,
                                   unit_w_override = uw)
      eta_va <- stats::predict(ff, dva, type = "link") + log(dva$exposure)
      dev_mat[i, fo] <- sum(poisson()$dev.resids(dva$y, exp(eta_va), rep(1, length(va))))
    }
  }
  expect_identical(pinned, 1L)
  expect_equal(unname(as.matrix(fit$cv$fold)), dev_mat, tolerance = 1e-6)
})

# A numeric term's missing-value indicator is the fit's, recorded in its
# structure, whatever newdata holds (#58).

test_that("predict() gives a numeric term the fit's indicator, one NA term (#58)", {
  withr::local_seed(4)
  n <- 2000L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  x1[sample(n, 200)] <- NA
  y <- stats::rpois(n, exp(-1 + 0.3 * ifelse(is.na(x1), 0, x1) + 0.2 * x2 + 0.5 * is.na(x1)))
  d <- data.frame(y, x1, x2)
  fit <- act_fit(y ~ t_linear(x1, na = "level") + t_linear(x2, na = "level"),
                 family = poisson(), data = d)
  b <- coef(fit)
  expect_identical(names(b), c("(Intercept)", "x1(missing)", "x1", "x2"))
  g <- glm_tight(y ~ is.na(x1) + ifelse(is.na(x1), 0, x1) + x2, family = poisson(), data = d)
  expect_equal(unname(b), unname(coef(g)), tolerance = 1e-8)
  hand <- function(nd) b[["(Intercept)"]] + b[["x1(missing)"]] * is.na(nd$x1) +
    b[["x1"]] * ifelse(is.na(nd$x1), 0, nd$x1) + b[["x2"]] * nd$x2
  nd <- data.frame(x1 = c(0.5, 1, NA), x2 = c(0.3, -1, 2))
  expect_equal(predict(fit, nd), hand(nd), tolerance = 1e-12)
  # newdata without a missing value keeps the indicator, at 0.
  expect_equal(predict(fit, nd[1:2, ]), hand(nd[1:2, ]), tolerance = 1e-12)
  # A missing value of x2, which had none in the fit, is refused by name;
  # it used to shift the columns.
  expect_error(predict(fit, data.frame(x1 = c(0.5, 1), x2 = c(NA, 0.3))),
               class = "zuactglm_error_data")
  expect_snapshot(predict(fit, data.frame(x1 = c(0.5, 1), x2 = c(NA, 0.3))), error = TRUE)
  # The columns are checked by name, not only by count.
  renamed <- fit
  names(renamed$coefficients)[2:3] <- c("x1", "x1(missing)")
  expect_error(predict(renamed, nd), class = "zuactglm_error_data")
  expect_snapshot(predict(renamed, nd), error = TRUE)
})

test_that("predict() gives numeric terms the fit's indicators, two NA terms and a spline (#58)", {
  withr::local_seed(58)
  n <- 2000L
  d <- data.frame(x1 = stats::rnorm(n), x2 = stats::runif(n, 0, 10))
  d$y <- stats::rpois(n, exp(-1 + 0.3 * d$x1 + 0.1 * d$x2))
  d$x1[sample(n, 150)] <- NA
  d$x2[sample(n, 150)] <- NA
  fit <- act_fit(y ~ t_linear(x1, na = "level") + t_spline(x2, df = 5, na = "level"),
                 family = poisson(), data = d)
  b <- coef(fit)
  expect_identical(names(b), c("(Intercept)", "x1(missing)", "x1", "x2(missing)",
                               paste0("x2[", 1:4, "]")))
  # The hand-built design: a missing spline value has the basis row of the
  # fit's training rows with one, so both are scored by the fit itself.
  nd <- data.frame(x1 = c(0.4, NA, 0.4, NA), x2 = c(3, 3, NA, NA))
  st <- fit$structure[[2]]
  basis <- function(x) splines::splineDesign(st$knots, x, 4L)[, -1L, drop = FALSE]
  row_na <- basis(st$knots[4])
  B <- rbind(basis(3), basis(3), row_na, row_na)
  hand <- b[["(Intercept)"]] + b[["x1(missing)"]] * is.na(nd$x1) +
    b[["x1"]] * ifelse(is.na(nd$x1), 0, nd$x1) + b[["x2(missing)"]] * is.na(nd$x2) +
    as.vector(B %*% b[paste0("x2[", 1:4, "]")])
  expect_equal(predict(fit, nd), hand, tolerance = 1e-12)
  # Each row alone, with or without missing values in newdata.
  for (i in seq_len(nrow(nd))) expect_equal(predict(fit, nd[i, ]), hand[i], tolerance = 1e-12)
  expect_identical(predict(fit, d), predict(fit, d)) # the training rows themselves
})

test_that("act_refit() keeps a live indicator whose slope the lasso dropped (#58)", {
  withr::local_seed(5)
  n <- 3000L
  f <- factor(sample(c("a", "b", "c"), n, TRUE))
  x <- stats::rnorm(n)
  x[sample(n, 400)] <- NA
  d <- data.frame(y = stats::rpois(n, exp(-1 + 0.3 * (f == "b") + 0.8 * is.na(x))), f, x)
  form <- y ~ t_nominal(f) + t_linear(x, penalty = "lasso", na = "level")
  fit <- act_fit(form, family = poisson(), data = d, lambda = 1000)
  expect_identical(fit$coefficients[["x"]], 0)
  expect_gt(abs(fit$coefficients[["x(missing)"]]), 0.5)
  rf <- act_refit(fit)
  expect_identical(names(rf$coefficients), c("(Intercept)", "f b", "f c", "x(missing)"))
  g <- glm_tight(y ~ f + is.na(x), family = poisson(), data = d)
  expect_equal(unname(rf$coefficients), unname(coef(g)), tolerance = 1e-8)
  expect_equal(unname(predict(rf$fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  # A tariff has no table for the indicator, so it refuses rather than
  # pricing the missing rows at the base rate.
  dir <- file.path(withr::local_tempdir(), "tariff")
  expect_error(act_tariff(fit, dir), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(fit, dir), error = TRUE)
  expect_false(dir.exists(dir))
  # A streamed fit's refit is the in-memory one (D23).
  f_str <- act_fit(form, family = poisson(), data = stream_of(d), lambda = 1000)
  expect_identical(act_refit(f_str)$coefficients, rf$coefficients)
})

test_that("a spline with missing values takes its knots from the observed values (#68)", {
  withr::local_seed(27)
  n <- 2000L
  x <- stats::runif(n, 18, 90)
  x[sample(n, 200)] <- NA
  d <- data.frame(x, y = stats::rpois(n, exp(-1 + 0.01 * ifelse(is.na(x), 50, x))))
  form <- y ~ t_spline(x, df = 5, na = "level", penalty = "none")
  fit <- act_fit(form, family = poisson(), data = d)
  obs <- x[!is.na(x)]
  knots <- c(rep(min(obs), 4), stats::quantile(obs, 0.5, names = FALSE), rep(max(obs), 4))
  expect_identical(fit$structure[[1]]$knots, knots)
  expect_identical(fit$empty_levels, list(x = character(0)))
  # Oracle: glm() on the observed values' basis plus the indicator, a
  # missing value placed at the lower boundary knot, where the basis row
  # is zero once its first column is dropped, so the indicator is the
  # whole of its effect against the curve's reference.
  B <- splines::splineDesign(knots, ifelse(is.na(x), min(obs), x), 4L)[, -1L]
  expect_identical(max(abs(B[is.na(x), ])), 0)
  g <- glm_tight(d$y ~ is.na(x) + B, family = poisson())
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-8)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  # The ridge fit converges and meets KKT; with the fill at 0 as a knot it
  # needed more than 100 000 sweeps.
  ridge <- act_fit(y ~ t_spline(x, df = 8, na = "level"), family = poisson(), data = d,
                   lambda = 1)
  expect_kkt(ridge)
  # A streamed fit is the in-memory fit (D7).
  f_str <- act_fit(form, family = poisson(), data = stream_of(d))
  expect_identical(coef(f_str), coef(fit))
  expect_identical(f_str$structure, fit$structure)
  # A spline with no observed value has no knots to take.
  expect_error(act_fit(form, family = poisson(), data = d[is.na(d$x), ]),
               class = "zuactglm_error_data")
  expect_snapshot(act_fit(form, family = poisson(), data = d[is.na(d$x), ]), error = TRUE)
})

test_that("a numeric indicator with no kept rows is dropped and recorded (#68)", {
  withr::local_seed(68)
  n <- 1500L
  d <- data.frame(x = stats::runif(n, 0, 10), z = stats::rnorm(n),
                  exposure = stats::runif(n, 0.5, 1))
  d$y <- stats::rpois(n, d$exposure * exp(-1 + 0.1 * d$x + 0.2 * d$z))
  na <- sample(n, 100)
  d$x[na] <- NA
  d$z[na] <- NA
  d$w <- ifelse(is.na(d$x), 0, 1) # every missing value in a dropped row
  form <- y ~ t_spline(x, df = 5, na = "level") + t_linear(z, penalty = "lasso", na = "level")
  fit <- act_fit(form, family = poisson(), offset = log(exposure), weights = w, data = d,
                 lambda = 1)
  ref <- act_fit(form, family = poisson(), offset = log(exposure), data = d[!is.na(d$x), ],
                 lambda = 1)
  expect_identical(coef(fit), coef(ref))
  expect_identical(fit$dropped, 100L)
  expect_identical(fit$empty_levels, list(x = "(missing)", z = "(missing)"))
  expect_kkt(fit)
  # A missing value is priced as an empty (missing) factor level is, at the
  # base: its term at 0, the curve at its lower boundary knot and the slope
  # times 0.
  lo <- fit$structure[[1]]$knots[4]
  p <- predict(fit, data.frame(x = c(NA, lo, NA, 5), z = c(NA, 0, 0.5, NA)))
  expect_identical(p[1], p[2])
  expect_identical(p[1], fit$coefficients[["(Intercept)"]])
  expect_identical(p[3], predict(fit, data.frame(x = lo, z = 0.5)))
  expect_identical(p[4], predict(fit, data.frame(x = 5, z = 0)))
  # The unpenalised linear term alone, which used to stop on a singular
  # Hessian.
  lin <- act_fit(y ~ t_linear(z, na = "level"), family = poisson(), offset = log(exposure),
                 weights = w, data = d)
  g <- glm_tight(y ~ z, family = poisson(), offset = log(exposure), data = d[!is.na(d$z), ])
  expect_equal(unname(coef(lin)), unname(coef(g)), tolerance = 1e-8)
})

test_that("a CV fold whose training rows have no missing value pins the indicator at 0 (#68)", {
  withr::local_seed(681)
  n <- 900L
  d <- data.frame(pol = paste0("p", sample(1:60, n, TRUE)), exposure = stats::runif(n, 0.5, 1),
                  x = stats::rnorm(n))
  d$x[d$pol == "p9"] <- NA # one policy, so one training fold has no missing value
  d$y <- stats::rpois(n, 0.4 * d$exposure * exp(ifelse(is.na(d$x), -0.5, 0.3 * d$x)))
  form <- y ~ t_linear(x, penalty = "lasso", na = "level")
  k <- 4L
  nlam <- 4L
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = pol, k = k, nlambda = nlam)
  folds <- act_folds(d$pol, k)
  # Oracle: each fold refitted on its training rows alone, with the full
  # data's §6.4 weights, its validation rows scored with the term at 0 for
  # a missing value when the fold's training rows have none.
  terms <- zuactglm:::act_parse_terms(form, environment())
  nms <- names(fit$coefficients)
  dev_mat <- matrix(0, nlam, k)
  pinned <- 0L
  for (fo in seq_len(k)) {
    tr <- which(folds != fo)
    va <- which(folds == fo)
    none <- !anyNA(d$x[tr])
    pinned <- pinned + none
    uw <- fit$scale_weights[!(none & nms == "x(missing)")]
    dva <- d[va, ]
    if (none) dva$x[is.na(dva$x)] <- 0
    for (i in seq_len(nlam)) {
      ff <- zuactglm:::act_engine(terms, poisson(), d$y[tr], d[tr, ], log(d$exposure[tr]),
                                   rep(1, length(tr)), environment(),
                                   lambda = fit$path$lambda[i], max_coef = 4000, maxit = 50,
                                   tol = 1e-12, inner_maxit = 100000L, inner_tol = 1e-12,
                                   unit_w_override = uw)
      eta_va <- stats::predict(ff, dva, type = "link") + log(dva$exposure)
      dev_mat[i, fo] <- sum(poisson()$dev.resids(dva$y, exp(eta_va), rep(1, length(va))))
    }
  }
  expect_identical(pinned, 1L)
  expect_equal(unname(as.matrix(fit$cv$fold)), dev_mat, tolerance = 1e-6)
})
