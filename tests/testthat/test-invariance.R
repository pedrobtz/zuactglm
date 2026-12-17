# Stage 6: invariance — row permutation, level relabelling and linear
# rescaling leave the fitted model unchanged (up to floating-point order).

test_that("row permutation leaves the fit unchanged", {
  d <- stream_fixture()
  f1 <- act_fit(inv_form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  withr::local_seed(9)
  perm <- sample(nrow(d))
  f2 <- act_fit(inv_form, poisson(), offset = log(exposure), data = d[perm, ],
                lambda = 0.01)
  expect_equal(unname(coef(f2)), unname(coef(f1)), tolerance = 1e-8)
  expect_equal(f2$deviance, f1$deviance, tolerance = 1e-10)
  expect_equal(unname(predict(f2, d)), unname(predict(f1, d)),
               tolerance = 1e-8)
})

test_that("order-preserving level relabelling is bit-identical", {
  d <- stream_fixture()
  f1 <- act_fit(inv_form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  d2 <- d
  levels(d2$g) <- paste0("z", seq_along(levels(d$g))) # same lexicographic order
  f2 <- act_fit(inv_form, poisson(), offset = log(exposure), data = d2, lambda = 0.01)
  expect_identical(unname(coef(f2)), unname(coef(f1)))
  expect_identical(f2$deviance, f1$deviance)
})

test_that("order-swapping level relabelling permutes columns, not predictions", {
  d <- stream_fixture()
  f1 <- act_fit(inv_form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  d3 <- d
  levels(d3$g) <- rev(levels(d$g))
  f3 <- act_fit(inv_form, poisson(), offset = log(exposure), data = d3, lambda = 0.01)
  expect_equal(sort(unname(coef(f3))), sort(unname(coef(f1))), tolerance = 1e-10)
  expect_equal(unname(predict(f3, d3)), unname(predict(f1, d)), tolerance = 1e-8)
})

test_that("rescaling a covariate by 1e-10 rescales its coefficient by 1e10", {
  d <- stream_fixture()
  form <- y ~ t_linear(x1) + t_linear(x2)
  f1 <- act_fit(form, poisson(), offset = log(exposure), data = d, lambda = 0)
  d2 <- d
  d2$x1 <- d2$x1 * 1e-10
  f2 <- act_fit(form, poisson(), offset = log(exposure), data = d2, lambda = 0)
  expect_equal(unname(coef(f2)["x1"]), unname(coef(f1)["x1"]) * 1e10,
               tolerance = 1e-6)
  expect_equal(unname(coef(f2)["x2"]), unname(coef(f1)["x2"]), tolerance = 1e-8)
  expect_equal(unname(predict(f2, d2)), unname(predict(f1, d)), tolerance = 1e-8)
})

test_that("rescaling a ridge-penalised linear variable leaves the fitted values unchanged (#121)", {
  # A ridge on the standardised coefficient β·u (§6.4, D19) is the same
  # penalty whatever the variable's units: 10·x has u ten times larger and a
  # coefficient ten times smaller.
  d <- stream_fixture()
  d2 <- d
  d2$x1 <- 10 * d$x1
  for (fam in list(poisson(), gaussian())) {
    form <- y ~ t_nominal(g, penalty = "ridge") + t_linear(x1, penalty = "ridge", weight = 2) +
      t_linear(x2, penalty = "lasso")
    off <- if (fam$family == "poisson") log(d$exposure) else rep(0, nrow(d))
    f1 <- act_fit(form, fam, offset = off, data = d, lambda = 30)
    f2 <- act_fit(form, fam, offset = off, data = d2, lambda = 30)
    expect_equal(unname(predict(f2, d2)), unname(predict(f1, d)), tolerance = 1e-8,
                 label = fam$family)
    expect_equal(unname(coef(f2)["x1"]), unname(coef(f1)["x1"]) / 10, tolerance = 1e-8,
                 label = fam$family)
    expect_equal(unname(coef(f2)[names(coef(f2)) != "x1"]),
                 unname(coef(f1)[names(coef(f1)) != "x1"]), tolerance = 1e-8,
                 label = fam$family)
    # The ridge visibly shrinks x1, so the check is not vacuous.
    g <- act_fit(form, fam, offset = off, data = d, lambda = 0)
    expect_gt(abs(coef(g)[["x1"]] - coef(f1)[["x1"]]), 1e-3)
  }
})
