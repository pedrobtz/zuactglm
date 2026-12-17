# Empty factor levels (#36, D25): a declared level with no kept rows stays in
# the fit's structure and is taken out of estimation by a fixed rule. A fused
# level joins its more exposed neighbour, ties toward the base; a nominal level
# or an interaction cell joins the base.

test_that("an empty fused level joins its more exposed neighbour and prices as it (#36)", {
  d <- empty_fixture()
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d)
  expect_identical(fit$structure[[1]]$levels, letters[1:6])
  expect_identical(fit$empty_levels, list(f = "c"))
  map <- stats::setNames(letters[1:6], letters[1:6])
  map["c"] <- "b"
  d$fc <- collapse_levels(d$f, map)
  g <- glm_tight(y ~ fc, family = poisson(), offset = log(exposure), data = d)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  # A new row at the empty level prices as the level it joined.
  p <- level_predictions(fit, letters[1:6])
  expect_identical(p[["c"]], p[["b"]])
  nd <- data.frame(fc = factor("b", levels = levels(d$fc)), exposure = 1)
  expect_equal(p[["c"]], unname(predict(g, nd)), tolerance = 1e-8)
  tab <- act_groups(fit)[[1]]
  expect_identical(tab$level, letters[1:6])
  expect_identical(tab$empty, letters[1:6] == "c")
  expect_identical(tab$group[tab$level == "c"], tab$group[tab$level == "b"])
  expect_identical(tab$type[tab$level == "c"], "empty")
  expect_false(any(tab$type[tab$level != "c"] == "empty"))
})

test_that("empty fused levels follow the rule: ties toward the base, runs, ends, exposure (#36)", {
  d <- empty_rule_fixture()
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d)
  st <- fit$structure[[1]]
  expect_identical(st$base, "a")
  map <- c(a = "a", b = "b", c = "b", d = "d", e = "g", f = "g", g = "g", h = "g")
  expect_identical(fit$empty_levels, list(f = c("c", "e", "f", "h")))
  p <- level_predictions(fit, names(map))
  expect_identical(unname(p[names(map)]), unname(p[unname(map)]))
  d$fc <- collapse_levels(d$f, map)
  g <- glm_tight(y ~ fc, family = poisson(), offset = log(exposure), data = d)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  nd <- data.frame(fc = factor(unname(map), levels = levels(d$fc)), exposure = 1)
  expect_equal(unname(p), unname(predict(g, nd)), tolerance = 1e-8)
  # With the base above the tie, the tie goes up: b joins c, not a.
  withr::local_seed(365)
  up <- factor(rep(c("a", "c", "d"), c(30L, 30L, 60L)), levels = c("a", "b", "c", "d"),
               ordered = TRUE)
  d2 <- data.frame(f = up, exposure = 1, y = stats::rpois(120L, 1), w = 1)
  fit2 <- act_fit(y ~ t_fused(f), family = poisson(), data = d2)
  expect_identical(fit2$structure[[1]]$base, "d")
  p2 <- level_predictions(fit2, levels(up))
  expect_identical(p2[["b"]], p2[["c"]])
  # Exposure is the prior weights, as for the base: heavier weights on a make
  # it the more exposed neighbour, and b joins it.
  d2$w[d2$f == "a"] <- 1.5
  fit3 <- act_fit(y ~ t_fused(f), family = poisson(), weights = w, data = d2)
  p3 <- level_predictions(fit3, levels(up))
  expect_identical(p3[["b"]], p3[["a"]])
})

test_that("a penalised fit with an empty level is optimal and equals the fit without it (#36)", {
  d <- empty_fixture()
  dd <- d
  dd$f <- droplevels(d$f)
  dd$g <- droplevels(d$g)
  forms <- list(y ~ t_fused(f), y ~ t_fused(f, monotone = "increasing"),
                y ~ t_nominal(g, penalty = "lasso"), y ~ t_nominal(g, penalty = "ridge"))
  for (form in forms) {
    fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 2)
    expect_kkt(fit)
    ref <- act_fit(form, family = poisson(), offset = log(exposure), data = dd, lambda = 2)
    expect_identical(coef(fit), coef(ref))
    expect_identical(fit$deviance, ref$deviance)
  }
})

test_that("an empty nominal level maps to the base (#36)", {
  d <- empty_fixture()
  fit <- act_fit(y ~ t_nominal(g), family = poisson(), offset = log(exposure), data = d)
  expect_identical(fit$structure[[1]]$levels, letters[1:6])
  expect_identical(fit$empty_levels, list(g = "c"))
  base <- fit$structure[[1]]$base
  gl <- glm_tight(y ~ g, family = poisson(), offset = log(exposure), data = d) # drops c itself
  expect_equal(fit$deviance, gl$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(fit, d)), unname(gl$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  p <- level_predictions(fit, letters[1:6], var = "g", ordered = FALSE)
  expect_identical(p[["c"]], p[[base]])
  expect_identical(p[["c"]], unname(coef(fit)[["(Intercept)"]]))
  rel <- act_relativities(fit, "g")
  expect_identical(rel$level, letters[1:6])
  expect_identical(rel$empty, rel$level == "c")
  expect_identical(rel$relativity[rel$level == "c"], 1)
  expect_true(rel$merged_with_base[rel$level == "c"])
  expect_true(is.na(rel$lower[rel$level == "c"]))
})

test_that("an empty t_inter() cell maps to the base (#36)", {
  withr::local_seed(362)
  n <- 3000L
  d <- data.frame(a = factor(sample(c("x", "y", "z"), n, TRUE, prob = c(.4, .35, .25))),
                  b = factor(sample(c("p", "q"), n, TRUE, prob = c(.6, .4))))
  d <- d[!(d$a == "z" & d$b == "q"), ]
  d$exposure <- stats::runif(nrow(d), 0.5, 1)
  d$y <- stats::rpois(nrow(d), d$exposure * exp(0.3 * (d$a == "y") - 0.2 * (d$b == "q") +
                                                 0.4 * (d$a == "y" & d$b == "q")))
  fit <- act_fit(y ~ t_nominal(a) + t_nominal(b) + t_inter(a, b), family = poisson(),
                 offset = log(exposure), data = d)
  st <- fit$structure[[3]]
  expect_identical(c(st$base_f, st$base_g), c("x", "p"))
  expect_identical(fit$empty_levels, list(a = character(0), b = character(0), `a:b` = "z:q"))
  expect_identical(names(coef(fit)), c("(Intercept)", "a y", "a z", "b q", "a:b y:q"))
  # glm() with the one cell column that has rows.
  d$yq <- as.numeric(d$a == "y" & d$b == "q")
  gl <- glm_tight(y ~ a + b + yq, family = poisson(), offset = log(exposure), data = d)
  expect_equal(unname(predict(fit, d)), unname(gl$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  nd <- data.frame(a = factor(c("z", "y"), levels = levels(d$a)),
                   b = factor(c("q", "q"), levels = levels(d$b)), yq = c(0, 1), exposure = 1)
  expect_equal(unname(predict(fit, nd)), unname(predict(gl, nd)), tolerance = 1e-8)
  # Penalised, the empty cell is out of the problem and the fit is optimal.
  pen <- act_fit(y ~ t_nominal(a) + t_nominal(b) + t_inter(a, b, penalty = "lasso"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 1)
  expect_kkt(pen)
})

test_that("a level whose rows are all dropped is empty, and counted (#36)", {
  d <- empty_fixture()
  d$w <- ifelse(d$f == "e", 0, 1)
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), weights = w,
                 data = d)
  expect_identical(fit$empty_levels, list(f = c("c", "e")))
  expect_identical(fit$dropped, sum(d$f == "e"))
  d$off <- ifelse(d$f == "e", NA, log(d$exposure))
  fit2 <- act_fit(y ~ t_fused(f), family = poisson(), offset = off, data = d)
  expect_identical(fit2$empty_levels, fit$empty_levels)
  expect_equal(coef(fit2), coef(fit), tolerance = 1e-12)
})

test_that("a base naming an empty level, or a term with one level with rows, is a data error (#36)", {
  d <- empty_fixture()
  expect_error(act_fit(y ~ t_fused(f, base = "c"), family = poisson(),
                       offset = log(exposure), data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(y ~ t_nominal(g, base = "c"), family = poisson(),
                       offset = log(exposure), data = d),
               class = "zuactglm_error_data")
  one <- d
  one$f <- factor(rep("b", nrow(d)), levels = letters[1:6], ordered = TRUE)
  one$g <- factor(rep("b", nrow(d)), levels = letters[1:6])
  expect_error(act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = one),
               class = "zuactglm_error_data")
  expect_error(act_fit(y ~ t_nominal(g), family = poisson(), offset = log(exposure), data = one),
               class = "zuactglm_error_data")
  # An interaction whose only non-base cell has no rows has nothing to estimate.
  two <- data.frame(p = factor(rep(c("a", "a", "b"), 40)), q = factor(rep(c("a", "b", "a"), 40)),
                    y = rep(0:2, 40))
  expect_error(act_fit(y ~ t_nominal(p) + t_nominal(q) + t_inter(p, q), family = poisson(),
                       data = two),
               class = "zuactglm_error_data")
})

test_that("a streamed fit with empty levels is bit-identical to in-memory (#36)", {
  d <- empty_fixture()
  withr::local_seed(366)
  d$h <- factor(sample(c("u", "v", "w"), nrow(d), TRUE), levels = c("u", "v", "w", "x"))
  form <- y ~ t_fused(f) + t_nominal(h, penalty = "lasso")
  f_mem <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 2)
  f_str <- act_fit(form, family = poisson(), offset = log(exposure), data = stream_of(d),
                   lambda = 2)
  expect_identical(f_mem$empty_levels, list(f = "c", h = "x"))
  expect_identical(coef(f_str), coef(f_mem))
  expect_identical(f_str$empty_levels, f_mem$empty_levels)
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

test_that("the refit of a fit with an empty level equals glm() on the collapsed factor (#36)", {
  d <- empty_fixture()
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure), data = d,
                 lambda = 200)
  g <- act_groups(fit)[[1]]
  expect_lt(length(unique(g$group)), 5L) # the lasso merged something besides c
  r <- act_refit(fit)
  d$coll <- factor(g$group[match(as.character(d$f), g$level)])
  gm <- glm_tight(y ~ coll, family = poisson(), offset = log(exposure), data = d)
  expect_equal(r$fit$deviance, gm$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(r$fit, d)), unname(gm$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  nd <- data.frame(f = factor("c", levels = letters[1:6], ordered = TRUE), exposure = 1)
  cg <- factor(g$group[g$level == "c"], levels = levels(d$coll))
  expect_equal(unname(predict(r$fit, nd)), unname(predict(gm, data.frame(coll = cg, exposure = 1))),
               tolerance = 1e-8)
  rel <- act_relativities(fit, "f")
  expect_identical(rel$empty, rel$level == "c")
  expect_identical(rel$relativity[rel$level == "c"], rel$relativity[rel$level == "b"])
  expect_identical(rel$group[rel$level == "c"], rel$group[rel$level == "b"])
})

test_that("act_tariff() prices an empty level as the group it joined and records it (#36)", {
  d <- empty_fixture()
  withr::local_seed(363)
  d$h <- factor(sample(c("u", "v", "w"), nrow(d), TRUE), levels = c("u", "v", "w", "x"))
  fit <- act_fit(y ~ t_fused(f) + t_nominal(h), family = poisson(), offset = log(exposure),
                 data = d, lambda = 2)
  dir <- file.path(withr::local_tempdir(), "tariff")
  out <- act_tariff(fit, dir)
  tf <- utils::read.csv(file.path(dir, "tariff_1_f.csv"))
  th <- utils::read.csv(file.path(dir, "tariff_2_h.csv"))
  expect_identical(tf$level, letters[1:6])
  expect_identical(tf$empty, tf$level == "c")
  expect_identical(tf$relativity[tf$level == "c"], tf$relativity[tf$level == "b"])
  expect_identical(th$level, c("u", "v", "w", "x"))
  expect_identical(th$empty, th$level == "x")
  expect_identical(th$relativity[th$level == "x"], 1)
  # The tables alone price new rows at the empty levels as the refit does.
  base <- utils::read.csv(file.path(dir, "base_rate.csv"))$base_rate
  nd <- data.frame(f = factor(c("c", "c", "a"), levels = letters[1:6], ordered = TRUE),
                   h = factor(c("x", "u", "x"), levels = levels(d$h)), exposure = 1)
  rate <- base * tf$relativity[match(as.character(nd$f), tf$level)] *
    th$relativity[match(as.character(nd$h), th$level)]
  expect_equal(rate, unname(predict(act_refit(fit)$fit, nd, type = "response")),
               tolerance = 1e-12)
  expect_identical(out$document$empty_levels, list(f = list("c"), h = list("x")))
  skip_if_not_installed("zujson")
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  expect_identical(unlist(doc$empty_levels$f), "c")
  expect_identical(unlist(doc$empty_levels$h), "x")
  expect_identical(vapply(doc$tables$f, function(r) r$empty, logical(1)), tf$empty)
})

test_that("a level empty in one training fold joins by the same rule there (#36)", {
  withr::local_seed(364)
  n <- 900L
  d <- data.frame(pol = paste0("p", sample(1:60, n, TRUE)), x1 = stats::rnorm(n),
                  exposure = stats::runif(n, 0.5, 1))
  d$h <- factor(sample(c("u", "v", "w"), n, TRUE, prob = c(.5, .3, .2)),
                levels = c("u", "v", "w", "e"))
  # d is more exposed than b, so c joins d, away from the base a.
  d$f <- factor(sample(c("a", "b", "d", "e"), n, TRUE, prob = c(.4, .1, .3, .2)),
                levels = c("a", "b", "c", "d", "e"), ordered = TRUE)
  # h = e and f = c each live in one policy, so one training fold lacks each.
  d$h[d$pol == "p7"] <- "e"
  d$f[d$pol == "p9"] <- "c"
  d$y <- stats::rpois(n, 0.4 * d$exposure * exp(0.4 * d$x1 + 0.3 * (d$h == "v") +
                                                   0.2 * as.integer(d$f)))
  form <- y ~ t_nominal(h, penalty = "lasso") + t_fused(f) + t_linear(x1, penalty = "lasso")
  k <- 4L
  nlam <- 4L
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = pol, k = k, nlambda = nlam)
  expect_identical(fit$empty_levels, list(h = character(0), f = character(0)))
  folds <- act_folds(d$pol, k)
  expect_false(folds[d$pol == "p7"][1] == folds[d$pol == "p9"][1]) # two different folds
  # Oracle: each fold refitted on its training rows alone, where the level is
  # empty and the fit's own rule applies, with the full data's §6.4 weights
  # held fixed (the weight of the step inside the joined group left out),
  # then scored on the fold's validation rows.
  terms <- zuactglm:::act_parse_terms(form, environment())
  nms <- names(fit$coefficients)
  dev_mat <- matrix(0, nlam, k)
  for (fo in seq_len(k)) {
    tr <- which(folds != fo)
    va <- which(folds == fo)
    drop <- character(0)
    if (!any(d$h[tr] == "e")) drop <- c(drop, "h e")
    if (!any(d$f[tr] == "c")) {
      # c's neighbours are b and d; c joins the more exposed, and the step
      # out of the joined group farther from the base is the one fixed.
      nb <- if (sum(d$f[tr] == "b") >= sum(d$f[tr] == "d")) "b" else "d"
      expect_identical(nb, "d")
      drop <- c(drop, if (nb == "b") "f c" else "f d")
    }
    uw <- fit$scale_weights[!nms %in% drop]
    for (i in seq_len(nlam)) {
      ff <- zuactglm:::act_engine(terms, poisson(), d$y[tr], d[tr, ], log(d$exposure[tr]),
                                   rep(1, length(tr)), environment(),
                                   lambda = fit$path$lambda[i], max_coef = 4000, maxit = 50,
                                   tol = 1e-12, inner_maxit = 10000L, inner_tol = 1e-12,
                                   unit_w_override = uw)
      eta_va <- stats::predict(ff, d[va, ], type = "link") + log(d$exposure[va])
      dev_mat[i, fo] <- sum(poisson()$dev.resids(d$y[va], exp(eta_va), rep(1, length(va))))
    }
  }
  expect_equal(unname(as.matrix(fit$cv$fold)), dev_mat, tolerance = 1e-6)
  # A fold whose training rows lack the base cannot estimate the term.
  expect_error(act_fit(y ~ t_nominal(h, penalty = "lasso", base = "e"), family = poisson(),
                       offset = log(exposure), data = d, lambda = "cv", group = pol,
                       k = k, nlambda = 2L, inner_maxit = 100000L),
               class = "zuactglm_error_data")
})
