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
  ref <- glm(y ~ grp, family = poisson(), offset = log(exposure), data = d)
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
  ref <- glm(y ~ a2, family = poisson(), offset = log(exposure), data = d)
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
