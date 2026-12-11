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

test_that("merged levels share one value; merged-with-base levels are flagged, not zero-width", {
  d <- fused_pricing_fixture()
  fit <- act_fit(fused_pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 60)
  g <- act_groups(fit)[[1]]
  expect_gt(length(unique(g$group)), 1L)
  st <- fit$structure[[1]]
  base_grp <- g$group[g$level == st$base]
  merged <- g$level[g$group == base_grp & g$level != st$base]
  expect_gt(length(merged), 0L) # the fixture merges levels into the base
  rel <- act_relativities(fit, "f")
  grp_of <- stats::setNames(g$group, g$level)
  # every level shares the relativity of its merged group
  for (lv in levels(d$f)) {
    same <- names(grp_of)[grp_of == grp_of[[lv]]]
    vals <- rel$relativity[rel$level %in% same]
    expect_true(all(vals == vals[1]))
    expect_equal(vals[1], rel$relativity[rel$level == lv])
  }
  # merged-with-base levels carry the flag and NA intervals, not [1, 1]
  expect_true(all(rel$merged_with_base[rel$level %in% merged]))
  expect_true(all(is.na(rel$lower[rel$level %in% merged])))
  expect_true(all(is.na(rel$upper[rel$level %in% merged])))
  expect_equal(rel$relativity[rel$level %in% merged], rep(1, length(merged)))
  expect_equal(rel$relativity[rel$level == st$base], 1)
  # a level in its own group keeps a genuine Wald interval
  solo <- setdiff(levels(d$f), names(grp_of)[grp_of == base_grp])
  expect_false(any(rel$merged_with_base[rel$level %in% solo]))
})

test_that("only interval = \"refit\" is accepted in v0.1.0 (D15)", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  expect_error(act_relativities(fit, "a", interval = "bootstrap"))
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
