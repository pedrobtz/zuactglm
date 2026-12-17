test_that("the inner solver equals the brute-force oracle on small problems", {
  withr::local_seed(2026)
  cases <- list(
    # plain lasso
    list(g = c(3, -4, 1, 0.5, -2, 1.5), la = c(1, 1, 0.5, 0.2, 0, 1),
         ri = rep(0, 6), lo = rep(-Inf, 6), hi = rep(Inf, 6)),
    # lasso with a rare-level (small) penalty weight and ridge mix
    list(g = c(2, -1, 0.5, 4, 3, -3), la = c(0.2, 2, 0, 1, 0.5, 1.5),
         ri = c(0, 0, 0.5, 0.3, 0, 0.2), lo = rep(-Inf, 6), hi = rep(Inf, 6)),
    # box bounds
    list(g = c(5, -5, 0.1, 2, -1), la = rep(0, 5), ri = rep(0.1, 5),
         lo = c(-1, -Inf, 0, -2, -Inf), hi = c(Inf, 2, Inf, Inf, 0.5)),
    # sign bounds with lasso
    list(g = c(-3, 2, 1, -1), la = c(0.5, 0.5, 0.3, 0.2), ri = c(0, 0, 0, 0),
         lo = c(0, -Inf, 0, -Inf), hi = c(Inf, 0, Inf, 0)),
    # non-zero bounds that bind while coupled free coordinates move: the
    # oracle must carry the bound values to the free block's right-hand side
    list(g = c(-200, 10, 5, 150), la = c(0, 0, 0.5, 0), ri = rep(0, 4),
         lo = c(-1, -Inf, -Inf, -Inf), hi = c(Inf, Inf, Inf, 2))
  )
  for (i in seq_along(cases)) {
    c <- cases[[i]]
    p <- length(c$g)
    X <- matrix(rnorm(30 * p), 30, p)
    H <- crossprod(X) + diag(p) * 0.1
    out <- .Call(zuactglm:::C_zag_inner, H, c$g, NULL, c$la, c$ri, c$lo, c$hi, 10000L, 1e-13, NULL)
    ora <- inner_oracle(H, c$g, c$la, c$ri, c$lo, c$hi)
    expect_equal(out$beta, ora$beta, tolerance = 1e-9,
                 info = sprintf("case %d", i))
    expect_true(out$kkt <= 1e-8, label = sprintf("kkt case %d", i))
    # identical zero and bound pattern
    expect_identical(out$beta == 0, ora$beta == 0, info = sprintf("case %d", i))
    expect_identical(out$beta == c$lo, ora$beta == c$lo, info = sprintf("case %d", i))
    expect_identical(out$beta == c$hi, ora$beta == c$hi, info = sprintf("case %d", i))
  }
  # The last case holds both of its non-zero bounds.
  expect_identical(out$beta[c(1L, 4L)], c(-1, 2))
})

test_that("penalty = \"none\" and lambda = 0 reproduce the glm() coefficients", {
  d <- fit_fixture()
  f0 <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                offset = log(exposure), data = d, lambda = 0)
  f1 <- act_fit(y ~ t_nominal(a, penalty = "none") + t_linear(x, penalty = "none"),
                family = poisson(), offset = log(exposure), data = d, lambda = 3)
  g <- glm_tight(y ~ a + x, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f0$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(f1$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f1, d)), unname(g$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
})
