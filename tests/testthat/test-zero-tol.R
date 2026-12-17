# The one tolerance below which a coefficient, step or relativity change is
# zero (act_zero_tol, 1e-8), straddled at 1e-9 and 1e-7 wherever it decides
# something (#119). Each fit is moved by hand to the straddling value, and
# the oracle is glm() on the structure the value implies.

zero_tol_data <- function(seed) {
  withr::local_seed(seed)
  n <- 800L
  d <- data.frame(f = factor(sample(c("a", "b", "c"), n, TRUE, c(0.5, 0.3, 0.2))),
                  x = rnorm(n), exposure = runif(n, 0.2, 1))
  d$y <- rpois(n, d$exposure * exp(-1 + 0.4 * (d$f == "b") - 0.3 * (d$f == "c") + 0.2 * d$x))
  d
}

test_that("a level within the tolerance of the base is merged in its relativity table", {
  d <- zero_tol_data(1191L)
  fit <- act_fit(y ~ t_nominal(f, penalty = "lasso") + t_linear(x), poisson(),
                 offset = log(exposure), data = d, lambda = 0.01)
  expect_identical(fit$structure[[1]]$base, "a")
  expect_true(all(abs(coef(fit)[c("f b", "f c")]) > 0.1))
  at <- function(v) { fit$coefficients[["f b"]] <- v; act_relativities(fit, "f") }
  # 1e-9: b is merged with the base, as glm() prices it on the merged factor.
  merged <- at(1e-9)
  d$fm <- factor(ifelse(d$f == "c", "c", "a"), levels = c("a", "c"))
  gm <- glm_tight(y ~ fm + x, poisson(), offset = log(exposure), data = d)
  expect_identical(merged$merged_with_base, c(FALSE, TRUE, FALSE))
  expect_identical(merged$relativity[2], 1)
  expect_equal(merged$relativity[3], exp(unname(coef(gm)[["fmc"]])), tolerance = 1e-8)
  # 1e-7: b keeps a level of its own, as glm() on the whole factor.
  apart <- at(1e-7)
  g <- glm_tight(y ~ f + x, poisson(), offset = log(exposure), data = d)
  expect_identical(apart$merged_with_base, c(FALSE, FALSE, FALSE))
  expect_equal(apart$relativity[2:3], exp(unname(coef(g)[c("fb", "fc")])), tolerance = 1e-8)
})

test_that("a relativity that moves by less than the tolerance is unchanged in act_compare()", {
  d <- zero_tol_data(1192L)
  old <- act_fit(y ~ t_nominal(f), poisson(), offset = log(exposure), data = d)
  # An offset raised by delta on level b's rows lowers b's maximum-likelihood
  # relativity by the factor exp(-delta) and leaves the base's alone.
  cmp_at <- function(delta) {
    d$o <- log(d$exposure) + delta * (d$f == "b")
    new <- act_fit(y ~ t_nominal(f), poisson(), offset = o, data = d)
    act_compare(old, new, d)$changes
  }
  for (delta in c(1e-9, 1e-7)) {
    ch <- cmp_at(delta)
    b <- ch$level == "b"
    expect_equal(ch$ratio[b], exp(-delta), tolerance = 1e-11)
    expect_identical(ch$status[b], if (delta < 1e-8) "unchanged" else "moved",
                     label = sprintf("status of b at delta = %g", delta))
    expect_identical(ch$status[!b], c("unchanged", "unchanged"))
  }
})

test_that("a term within the tolerance of zero is dropped from a tariff, one above it refused", {
  d <- zero_tol_data(1193L)
  fit <- act_fit(y ~ t_nominal(f) + t_linear(x), poisson(), offset = log(exposure), data = d)
  at <- function(v) { fit$coefficients[["x"]] <- v; fit }
  dir <- withr::local_tempdir()
  # 1e-9: x is a term the lasso dropped, gone from the refit, and the tariff
  # prices f alone, as glm() without x.
  out <- act_tariff(at(1e-9), file.path(dir, "dropped"))
  g <- glm_tight(y ~ f, poisson(), offset = log(exposure), data = d)
  tab <- utils::read.csv(out$files[[1]])
  expect_equal(tab$relativity, unname(c(1, exp(coef(g)[c("fb", "fc")]))), tolerance = 1e-8)
  # 1e-7: x is a linear term, which a tariff of level tables cannot carry.
  expect_error(act_tariff(at(1e-7), file.path(dir, "kept")), class = "zuactglm_error_data")
  expect_false(dir.exists(file.path(dir, "kept")))
})

test_that("fused levels within the tolerance of each other are one group", {
  d <- zero_tol_data(1194L)
  d$o <- factor(d$f, levels = c("a", "b", "c"), ordered = TRUE)
  fit <- act_fit(y ~ t_fused(o, base = "a"), poisson(), offset = log(exposure), data = d,
                 lambda = 0.001)
  at <- function(step) {
    fit$coefficients[["o c"]] <- fit$coefficients[["o b"]] + step
    act_groups(fit)$o
  }
  expect_identical(at(1e-9)$group, c(1L, 2L, 2L))
  expect_identical(at(1e-7)$group, c(1L, 2L, 3L))
})

test_that("an exposure below zero is refused whatever the total (#119)", {
  d <- zero_tol_data(1195L)
  fit <- act_fit(y ~ t_nominal(f), poisson(), offset = log(exposure), data = d)
  e <- d$exposure
  neg <- replace(e, 1L, -1e-300) # the total stays positive
  expect_gt(sum(neg), 0)
  expect_error(act_lift(fit, d, exposure = neg), class = "zuactglm_error_data")
  expect_error(act_gini(fit, d, exposure = neg), class = "zuactglm_error_data")
  expect_error(act_compare(fit, fit, d, exposure = neg), class = "zuactglm_error_data")
  # A row of zero exposure is a row with no weight, kept.
  zero <- replace(e, 1L, 0)
  expect_identical(act_lift(fit, d, exposure = zero)$lift$exposure,
                   act_lift(fit, d[-1L, ], exposure = zero[-1L])$lift$exposure)
})
