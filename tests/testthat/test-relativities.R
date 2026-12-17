# Stage 7: act_relativities() and predict(type = "relativity") (§5.3, D15).

test_that("relativities are exp() of the refit coefficients against the base", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  rel <- act_relativities(fit, "a")
  rf <- act_refit(fit)
  st <- fit$structure[[1]]
  expect_setequal(rel$level, st$levels)
  expect_equal(rel$relativity[rel$level == st$base], 1)
  expect_true(rel$base[rel$level == st$base])
  for (lv in setdiff(st$levels, st$base)) {
    nm <- paste0("a ", lv)
    if (nm %in% names(rf$coefficients))
      expect_equal(rel$relativity[rel$level == lv], exp(rf$coefficients[[nm]]),
                   tolerance = 1e-12)
    else
      expect_equal(rel$relativity[rel$level == lv], 1) # dropped: relativity 1
  }
  # term given by index works too
  expect_identical(act_relativities(fit, 1L), rel)
})

test_that("refit Wald intervals are exp(coef +/- 1.96 se) on the log link", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  rel <- act_relativities(fit, "a", interval = "refit")
  rf <- act_refit(fit)
  z <- stats::qnorm(0.975)
  st <- fit$structure[[1]]
  for (lv in setdiff(st$levels, st$base)) {
    nm <- paste0("a ", lv)
    if (nm %in% names(rf$coefficients)) {
      expect_equal(rel$lower[rel$level == lv],
                   exp(rf$coefficients[[nm]] - z * rf$se[[nm]]), tolerance = 1e-12)
      expect_equal(rel$upper[rel$level == lv],
                   exp(rf$coefficients[[nm]] + z * rf$se[[nm]]), tolerance = 1e-12)
    }
  }
})

test_that("fused groups and flags are aligned by level with a mid-order base (#25)", {
  d <- fused_midbase_fixture()
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure),
                 data = d, lambda = 20)
  g <- act_groups(fit)[[1]]
  expect_equal(g$group, c(1L, 2L, 2L, 3L, 4L)) # a | b c | d | e, base c
  rel <- act_relativities(fit, "f")
  expect_equal(rel$level, levels(d$f))
  expect_equal(rel$group, g$group[match(rel$level, g$level)])
  expect_equal(rel$merged_with_base, rel$level == "b")
  expect_equal(rel$base, rel$level == "c")
  # merged-with-base and base levels: relativity 1 and NA intervals, not [1, 1]
  expect_equal(rel$relativity[rel$level %in% c("b", "c")], c(1, 1))
  expect_true(all(is.na(rel$lower[rel$level %in% c("b", "c")])))
  expect_true(all(is.na(rel$upper[rel$level %in% c("b", "c")])))
  # free groups: exp() of glm() on the collapsed factor, with genuine intervals
  d$grp <- factor(g$group[match(as.character(d$f), g$level)])
  d$grp <- stats::relevel(d$grp, ref = "2")
  ref <- glm_tight(y ~ grp, family = poisson(), offset = log(exposure), data = d)
  for (lv in c("a", "d", "e")) {
    k <- g$group[g$level == lv]
    expect_equal(rel$relativity[rel$level == lv],
                 exp(unname(coef(ref)[paste0("grp", k)])), tolerance = 1e-8)
    expect_lt(rel$lower[rel$level == lv], rel$relativity[rel$level == lv])
    expect_gt(rel$upper[rel$level == lv], rel$relativity[rel$level == lv])
  }
})

test_that("a nominal level the lasso sets to zero is merged with the base (#25)", {
  d <- nominal_drop_fixture()
  fit <- act_fit(y ~ t_nominal(a, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 20)
  expect_equal(fit$structure[[1]]$base, "a")
  expect_equal(unname(fit$coefficients[["a d"]]), 0)
  expect_false(fit$coefficients[["a b"]] == 0)
  rel <- act_relativities(fit, "a")
  expect_equal(rel$merged_with_base, rel$level == "d")
  expect_equal(rel$group[rel$level == "d"], rel$group[rel$level == "a"])
  expect_equal(rel$relativity[rel$level == "d"], 1)
  expect_true(is.na(rel$lower[rel$level == "d"]))
  expect_true(is.na(rel$upper[rel$level == "d"]))
  # oracle: glm() with d merged into the base a
  d$a2 <- d$a
  d$a2[d$a2 == "d"] <- "a"
  d$a2 <- droplevels(d$a2)
  ref <- glm_tight(y ~ a2, family = poisson(), offset = log(exposure), data = d)
  for (lv in c("b", "c"))
    expect_equal(rel$relativity[rel$level == lv],
                 exp(unname(coef(ref)[paste0("a2", lv)])), tolerance = 1e-8)
})

test_that("a fully fused term gives relativities of 1, all merged with the base (#25)", {
  d <- fused_midbase_fixture()
  fit <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure),
                 data = d, lambda = 120)
  expect_length(unique(act_groups(fit)[[1]]$group), 1L)
  rel <- act_relativities(fit, "f")
  expect_equal(rel$relativity, rep(1, 5))
  expect_equal(rel$merged_with_base, rel$level != "c")
  expect_true(all(is.na(rel$lower)))
})

test_that("only interval = \"refit\" is accepted in v0.1.0 (D15)", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  expect_error(act_relativities(fit, "a", interval = "bootstrap"),
               class = "zuactglm_error_data")
})

test_that("non-factor terms and unknown terms are refused", {
  withr::local_seed(114)
  d <- pricing_fixture()
  d$x <- rnorm(nrow(d))
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                 offset = log(exposure), weights = exposure, data = d, lambda = 0)
  expect_error(act_relativities(fit, "x"), class = "zuactglm_error_data")
  expect_error(act_relativities(fit, "nope"), class = "zuactglm_error_data")
  expect_error(act_relativities(list(), "a"), class = "zuactglm_error_data")
})

test_that("predict(type = \"relativity\") is the response over the base rate", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0)
  base_rate <- exp(fit$coefficients[["(Intercept)"]])
  expect_equal(predict(fit, d, type = "relativity"),
               predict(fit, d, type = "response") / base_rate)
  # and equals the product of the per-term relativities (factor-only model)
  rel_a <- act_relativities(fit, "a")
  rel_b <- act_relativities(fit, "b")
  prod_rel <- rel_a$relativity[match(as.character(d$a), rel_a$level)] *
    rel_b$relativity[match(as.character(d$b), rel_b$level)]
  expect_equal(predict(fit, d, type = "relativity"), prod_rel, tolerance = 1e-12)
})

test_that("a term longer than one deparse line is named whole everywhere (#76)", {
  withr::local_seed(26)
  n <- 2000L
  d <- data.frame(age = runif(n, 18, 90), a = factor(sample(c("p", "q"), n, TRUE)))
  d$y <- rpois(n, exp(-1 + 0.01 * d$age + 0.3 * (d$a == "q")))
  form <- y ~ t_fused(cut(age, breaks = c(17, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 90))) +
    t_nominal(a)
  label <- "cut(age, breaks = c(17, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 90))"
  expect_gt(length(deparse(form[[3]][[2]][[2]])), 1L) # longer than one deparse line
  fit <- act_fit(form, family = poisson(), data = d, lambda = 2)
  expect_true(all(startsWith(names(coef(fit))[2:11], paste0(label, " "))))
  expect_length(predict(fit, d), n)
  g <- act_groups(fit)[[1]]
  expect_identical(unique(g$term), label)
  expect_gt(length(unique(g$group)), 1L)
  rf <- act_refit(fit)
  d$band <- factor(g$group[match(as.character(cut(d$age, c(17, 25, 30, 35, 40, 45, 50, 55, 60,
                                                         70, 80, 90))), g$level)])
  gm <- glm_tight(y ~ band + a, family = poisson(), data = d)
  expect_equal(unname(predict(rf$fit, d)), unname(gm$linear.predictors), tolerance = 1e-8)
  rel <- act_relativities(fit, label)
  expect_identical(unique(rel$variable), label)
  expect_equal(rel$relativity, unname(exp(predict(rf$fit, data.frame(
    age = c(20, 27, 32, 37, 42, 47, 52, 57, 65, 75, 85), a = "p")) -
      rf$coefficients[["(Intercept)"]])), tolerance = 1e-12)
  out <- withr::local_tempdir()
  act_tariff(fit, out)
  # The table is named by the term's position and its label made portable
  # and cut to 32 bytes (#62, D45).
  expect_true(file.exists(file.path(out, "tariff_1_cut_age__breaks___c_17__25__30__.csv")))
})

test_that("act_relativities() reaches a factor term behind an interaction of its variable (#76)", {
  withr::local_seed(26)
  n <- 2000L
  d <- data.frame(a = factor(sample(c("p", "q"), n, TRUE)),
                  b = factor(sample(c("r", "s"), n, TRUE)))
  d$y <- rpois(n, exp(-1 + 0.4 * (d$a == "q") + 0.2 * (d$b == "s")))
  fit <- act_fit(y ~ t_inter(a, b) + t_nominal(a, penalty = "lasso") + t_nominal(b),
                 family = poisson(), data = d, lambda = 1e-3)
  rel <- act_relativities(fit, "a")
  expect_identical(rel, act_relativities(fit, 2L))
  expect_identical(rel$level, c("p", "q"))
  cmp <- act_compare(fit, fit, d)
  expect_setequal(unique(cmp$changes$variable), c("a", "b"))
  expect_true(all(cmp$changes$status == "unchanged"))
})

test_that("relativities are refused unless the link is log, at all three entry points (#104)", {
  withr::local_seed(104)
  n <- 400L
  d <- data.frame(f = factor(sample(c("a", "b", "c"), n, TRUE)), x = stats::runif(n))
  eta_log <- c(a = 0, b = 0.3, c = -0.2)[as.character(d$f)]
  d$amount <- stats::rgamma(n, shape = 5, rate = 5 / exp(1 + eta_log))
  d$p <- stats::rbinom(n, 1, 0.3 + 0.2 * (d$f == "b"))
  d$count <- stats::rpois(n, exp(eta_log))
  # Each link a family accepts besides log, with a log-link fit beside it
  # that act_compare() is given on either side.
  fits <- list(
    identity = act_fit(amount ~ t_nominal(f), gaussian(), data = d),
    inverse = act_fit(amount ~ t_nominal(f), Gamma(), data = d),
    `1/mu^2` = act_fit(amount ~ t_nominal(f), inverse.gaussian(), data = d),
    logit = act_fit(p ~ t_nominal(f), binomial(), data = d)
  )
  log_fit <- act_fit(count ~ t_nominal(f), poisson(), data = d)
  for (link in names(fits)) {
    fit <- fits[[link]]
    expect_identical(fit$family$link, link)
    expect_error(act_relativities(fit, "f"), class = "zuactglm_error_data")
    expect_error(predict(fit, d, type = "relativity"), class = "zuactglm_error_data")
    expect_error(act_compare(fit, fit, d), class = "zuactglm_error_data")
    expect_error(act_compare(log_fit, fit, d), class = "zuactglm_error_data")
    expect_error(act_compare(fit, log_fit, d), class = "zuactglm_error_data")
    # The other scales and the refit's link-scale Wald output still serve
    # the fit.
    expect_equal(predict(fit, d, type = "response"), fit$family$linkinv(predict(fit, d)))
    rf <- act_refit(fit)
    expect_true(all(is.finite(rf$se)))
  }
  # The condition carries the link, and the message points to act_refit().
  err <- expect_error(act_relativities(fits$logit, "f"), class = "zuactglm_error_data")
  expect_identical(err$link, "logit")
  expect_snapshot(act_relativities(fits$logit, "f"), error = TRUE)
  # The log link is unchanged: the relativities and their intervals are
  # exp() of glm()'s coefficients and Wald intervals on the same design.
  rel <- act_relativities(log_fit, "f")
  base <- rel$level[rel$base]
  d$f <- stats::relevel(d$f, base)
  g <- stats::glm(count ~ f, poisson(), data = d, control = list(epsilon = 1e-14))
  ci <- exp(stats::confint.default(g))
  for (lv in setdiff(levels(d$f), base)) {
    at <- rel$level == lv
    expect_equal(rel$relativity[at], exp(unname(coef(g)[paste0("f", lv)])), tolerance = 1e-8)
    expect_equal(c(rel$lower[at], rel$upper[at]), unname(ci[paste0("f", lv), ]),
                 tolerance = 1e-8)
  }
})
