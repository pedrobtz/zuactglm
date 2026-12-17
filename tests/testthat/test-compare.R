# Stage 7: act_compare() — changes between two model versions (§5.3).

test_that("identical models report no change", {
  d <- pricing_fixture()
  fit1 <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  weights = exposure, data = d, lambda = 0.05)
  fit2 <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  weights = exposure, data = d, lambda = 0.05)
  cmp <- act_compare(fit1, fit2, d)
  expect_true(all(cmp$changes$status == "unchanged"))
  expect_gt(nrow(cmp$changes), 0L)
  expect_equal(unname(cmp$gini), rep(cmp$gini[[1]], 2))
  expect_setequal(cmp$changes$variable, c("a", "b"))
})

test_that("a moved level is reported with its old and new relativity", {
  d <- fused_pricing_fixture()
  old <- act_fit(fused_pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 1) # no merge
  new <- act_fit(fused_pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 60) # merges levels into the base
  cmp <- act_compare(old, new, d)
  moved <- cmp$changes[cmp$changes$status == "moved" & cmp$changes$variable == "f", ]
  expect_gt(nrow(moved), 0L) # the merged levels moved to relativity 1
  rel_old <- act_relativities(old, "f")
  rel_new <- act_relativities(new, "f")
  for (i in seq_len(nrow(moved))) {
    lv <- moved$level[i]
    expect_equal(moved$old[i], rel_old$relativity[rel_old$level == lv])
    expect_equal(moved$new[i], rel_new$relativity[rel_new$level == lv])
    expect_equal(moved$ratio[i], moved$new[i] / moved$old[i])
  }
  # unchanged levels agree with both relativity tables
  unch <- cmp$changes[cmp$changes$status == "unchanged", ]
  for (i in seq_len(nrow(unch))) {
    lv <- unch$level[i]; v <- unch$variable[i]
    r1 <- act_relativities(old, v); r2 <- act_relativities(new, v)
    expect_equal(unch$old[i], r1$relativity[r1$level == lv])
    expect_equal(unch$new[i], r2$relativity[r2$level == lv])
  }
})

test_that("act_compare refuses non-fits and reports Gini on the given data", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  expect_error(act_compare(fit, list(), d), class = "zuactglm_error_data")
  expect_error(act_compare(list(), fit, d), class = "zuactglm_error_data")
  cmp <- act_compare(fit, fit, d)
  expect_equal(unname(cmp$gini[1]), act_gini(fit, d))
  expect_equal(unname(cmp$gini[2]), act_gini(fit, d))
})

test_that("act_compare passes the exposure on to both Ginis (#29)", {
  withr::local_seed(29)
  d <- pricing_fixture(n = 300L, seed = 9L)
  fit1 <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  data = d, lambda = 0.05)
  fit2 <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  data = d, lambda = 0)
  d$other <- runif(300L, 0.1, 2)
  cmp <- act_compare(fit1, fit2, d, exposure = other)
  expect_identical(unname(cmp$gini), c(act_gini(fit1, d, exposure = other),
                                       act_gini(fit2, d, exposure = other)))
  expect_false(isTRUE(all.equal(unname(cmp$gini[1]), act_gini(fit1, d))))
})

test_that("a shared term with no common level is reported with no rows (#84)", {
  withr::local_seed(84)
  n <- 400L
  d1 <- data.frame(a = factor(sample(c("p", "q"), n, TRUE)), b = factor(sample(c("u", "v"), n, TRUE)))
  d1$y <- rpois(n, 1)
  d2 <- d1
  d2$a <- factor(ifelse(d1$a == "p", "r", "s"))
  old <- act_fit(y ~ t_nominal(a) + t_nominal(b), family = poisson(), data = d1)
  new <- act_fit(y ~ t_nominal(a) + t_nominal(b), family = poisson(), data = d2)
  # No data scores both fits, as each refuses the other's levels.
  expect_error(act_compare(old, new, d1), class = "zuactglm_error_data")
  # The table itself, with the Gini set aside: b's rows, none for a.
  local_mocked_bindings(act_holdout = function(fit, data, exposure) NULL,
                        act_gini_of = function(h) 0)
  cmp <- act_compare(old, new, d1)
  expect_identical(unique(cmp$changes$variable), "b")
  expect_identical(cmp$changes$level, c("u", "v"))
})

test_that("act_compare() rebases the new relativities to the old fit's base (#112)", {
  d <- pricing_fixture()
  old <- act_fit(pricing_form, family = poisson(), offset = log(exposure), data = d)
  # The same model on another base prices every row the same.
  new <- act_fit(y ~ t_nominal(a, penalty = "lasso", base = "c") + t_nominal(b),
                 family = poisson(), offset = log(exposure), data = d)
  expect_equal(predict(new, d, type = "response"), predict(old, d, type = "response"),
               tolerance = 1e-10)
  r_old <- act_relativities(old, "a")
  r_new <- act_relativities(new, "a")
  expect_false(r_old$level[r_old$base] == "c")
  cmp <- act_compare(old, new, d)
  ch <- cmp$changes[cmp$changes$variable == "a", ]
  expect_identical(ch$status, rep("unchanged", nrow(ch)))
  # Oracle: the new table divided by its relativity at the old base.
  b_old <- r_old$level[r_old$base]
  expect_identical(ch$new, r_new$relativity / r_new$relativity[r_new$level == b_old])
  expect_equal(ch$new, ch$old, tolerance = 1e-8)
  expect_identical(ch$new[ch$level == b_old], 1)
})

test_that("act_compare() takes both Ginis on one exposure, the old fit's by default (#112)", {
  d <- pricing_fixture(n = 300L, seed = 112L)
  old <- act_fit(pricing_form, family = poisson(), offset = log(exposure), data = d)
  # Without an offset the new fit's own default exposure is 1 per row.
  new <- act_fit(pricing_form, family = poisson(), data = d)
  cmp <- act_compare(old, new, d)
  expect_identical(cmp$gini[["old"]], act_gini(old, d))
  expect_identical(cmp$gini[["new"]], act_gini(new, d, exposure = exposure))
  expect_false(identical(cmp$gini[["new"]], act_gini(new, d)))
})
