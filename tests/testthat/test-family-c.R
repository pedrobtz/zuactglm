# The C kernels for Poisson and Gamma IRLS quantities (#39) against the
# families' own R functions, to the bit.

family_inputs <- function(n = 2600L) {
  withr::local_seed(39)
  eta <- c(-800, -40, 0, 30, rnorm(n - 4L, sd = 2))
  list(
    eta = eta,
    y = c(0, 0, 1, 2, rpois(n - 4L, 1.3) * runif(n - 4L, 0.5, 2)),
    wt = runif(n, 0.1, 3),
    ok = rnorm(n, sd = 0.5)
  )
}

test_that("C means, deviance and working values equal the R family functions (#39)", {
  x <- family_inputs()
  for (fam in list(poisson(), Gamma(link = "log"))) {
    code <- zuactglm:::act_family_code(fam)
    mu <- fam$linkinv(x$eta)
    mu_eta <- fam$mu.eta(x$eta)
    w <- x$wt * mu_eta^2 / fam$variance(mu)
    z <- x$eta + (x$y - mu) / mu_eta - x$ok
    dev <- fam$dev.resids(x$y, mu, x$wt)
    for (threads in c(1L, 3L)) {
      expect_identical(.Call(zuactglm:::C_zag_family_mu, code, x$eta, threads), mu)
      expect_identical(.Call(zuactglm:::C_zag_family_dev, code, x$y, mu, x$wt, threads), dev)
      expect_identical(.Call(zuactglm:::C_zag_family_wz, code, x$y, x$wt, x$ok, x$eta, mu,
                             threads), list(w, z))
    }
  }
})

test_that("only stats' Poisson and log-link Gamma families take the C kernels (#39)", {
  expect_identical(zuactglm:::act_family_code(poisson()), 1L)
  expect_identical(zuactglm:::act_family_code(Gamma(link = "log")), 2L)
  expect_null(zuactglm:::act_family_code(Gamma()))
  expect_null(zuactglm:::act_family_code(poisson(link = "sqrt")))
  expect_null(zuactglm:::act_family_code(quasipoisson()))
  expect_null(zuactglm:::act_family_code(binomial()))
  expect_null(zuactglm:::act_family_code(gaussian()))
  expect_null(zuactglm:::act_family_code(act_tweedie(1.5)))
  edited <- poisson()
  edited$dev.resids <- function(y, mu, wt) 2 * wt * (y * log(pmax(y, 1) / mu) - (y - mu))
  expect_null(zuactglm:::act_family_code(edited))
})

test_that("fits through the C kernels equal fits through the R functions (#39)", {
  withr::local_seed(7)
  n <- 3000L
  d <- data.frame(a = factor(sample(letters[1:5], n, TRUE)), x = rnorm(n),
                  o = factor(sample(1:6, n, TRUE), ordered = TRUE),
                  exposure = runif(n, 0.2, 1))
  d$y <- rpois(n, d$exposure * exp(0.3 * d$x + (as.integer(d$a) - 3) / 4))
  d$s <- rgamma(n, shape = 2, rate = 2 / exp(0.2 * d$x))
  # The same functions behind a wrapper the kernels do not recognise.
  in_r <- function(fam) {
    dr <- fam$dev.resids
    fam$dev.resids <- function(y, mu, wt) dr(y, mu, wt)
    fam
  }
  form <- y ~ t_nominal(a, penalty = "lasso") + t_linear(x) + t_fused(o)
  for (lambda in list(0.002, "path")) {
    f_c <- act_fit(form, poisson(), offset = log(exposure), data = d, lambda = lambda,
                   nlambda = 6, threads = 2L)
    f_r <- act_fit(form, in_r(poisson()), offset = log(exposure), data = d, lambda = lambda,
                   nlambda = 6, threads = 2L)
    expect_identical(coef(f_c), coef(f_r))
    expect_identical(f_c$deviance, f_r$deviance)
  }
  g_c <- act_fit(s ~ t_nominal(a) + t_linear(x), Gamma(link = "log"), data = d, lambda = 0)
  g_r <- act_fit(s ~ t_nominal(a) + t_linear(x), in_r(Gamma(link = "log")), data = d, lambda = 0)
  expect_identical(coef(g_c), coef(g_r))
  expect_identical(g_c$deviance, g_r$deviance)
})

test_that("the C family kernels refuse malformed input (#39)", {
  x <- family_inputs(10L)
  mu <- exp(x$eta)
  expect_error(.Call(zuactglm:::C_zag_family_mu, 3L, x$eta, 1L), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_mu, 1, x$eta, 1L), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_mu, 1L, 1:3, 1L), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_mu, 1L, x$eta, 0L), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_dev, 1L, x$y[-1], mu, x$wt, 1L),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_dev, 2L, as.integer(round(x$y)), mu, x$wt, 1L),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_wz, 1L, x$y, x$wt, x$ok[-1], x$eta, mu, 1L),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_wz, 1L, x$y, x$wt, x$ok, x$eta, mu[-1], 1L),
               class = "zuactglm_error_data")
})
