# Every refusal of the exported API that an R call can reach, by its
# condition class, and the documented options no other test passed (#89).

test_that("a family that is not one, or with a link the engine lacks, is refused (#89)", {
  d <- fit_fixture(100L, 89L)
  expect_error(act_fit(y ~ t_linear(x), family = "poisson", data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(y ~ t_linear(x), family = poisson(link = "sqrt"), data = d),
               class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_linear(x), family = poisson(link = "sqrt"), data = d), error = TRUE)
})

test_that("a term of the wrong type, or a base that is not a level, is refused (#89)", {
  d <- fit_fixture(100L, 89L)
  d$ch <- as.character(d$a)
  expect_error(act_fit(y ~ t_nominal(x), data = d), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_nominal(x), data = d), error = TRUE)
  expect_error(act_fit(y ~ t_linear(ch), data = d), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_linear(ch), data = d), error = TRUE)
  expect_error(act_fit(y ~ t_spline(ch), data = d), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_spline(ch), data = d), error = TRUE)
  expect_error(act_fit(y ~ t_nominal(a, base = "z"), data = d), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_nominal(a, base = "z"), data = d), error = TRUE)
  expect_error(act_fit(y ~ t_fused(a, base = "z"), data = d), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_fused(a, base = "z"), data = d), error = TRUE)
  # A penalised linear term with one value has no scale (§6.4).
  d$two <- 2
  expect_error(act_fit(y ~ t_nominal(a) + t_linear(two, penalty = "lasso"), data = d,
                       lambda = 1), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_nominal(a) + t_linear(two, penalty = "lasso"), data = d,
                          lambda = 1), error = TRUE)
})

test_that("knots that do not give df basis columns are refused (#89)", {
  d <- fit_fixture(100L, 89L)
  expect_error(act_fit(y ~ t_spline(v, df = 5, knots = c(rep(0, 4), rep(1, 4))), data = d),
               class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_spline(v, df = 5, knots = c(rep(0, 4), rep(1, 4))), data = d),
                  error = TRUE)
})

test_that("a start, or a group key, of the wrong length is refused (#89)", {
  d <- fit_fixture(100L, 89L)
  expect_error(act_fit(y ~ t_linear(x), data = d, start = c(0, 0, 0)),
               class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_linear(x), data = d, start = c(0, 0, 0)), error = TRUE)
  expect_error(act_fit(y ~ t_linear(x, penalty = "lasso"), data = d, lambda = "cv",
                       group = d$a[-1]), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_linear(x, penalty = "lasso"), data = d, lambda = "cv",
                          group = d$a[-1]), error = TRUE)
})

test_that("a column that is a factor in some batches only is refused (#89)", {
  d <- fit_fixture(100L, 89L)
  src <- function() {
    b <- split(d, rep(1:2, each = 50))
    b[[2]]$a <- as.character(b[[2]]$a)
    b
  }
  expect_error(act_fit(y ~ t_nominal(a), data = src), class = "zuactglm_error_data")
  expect_snapshot(act_fit(y ~ t_nominal(a), data = src), error = TRUE)
})

test_that("functions given something other than a fit or a data frame refuse it (#89)", {
  d <- fit_fixture(100L, 89L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(), offset = log(exposure),
                 data = d)
  expect_error(act_groups(list()), class = "zuactglm_error_data")
  expect_snapshot(act_groups(list()), error = TRUE)
  expect_error(act_path(list()), class = "zuactglm_error_data")
  expect_snapshot(act_path(list()), error = TRUE)
  expect_error(act_refit(list()), class = "zuactglm_error_data")
  expect_snapshot(act_refit(list()), error = TRUE)
  expect_error(predict(fit, as.matrix(d[c("x", "exposure")])), class = "zuactglm_error_data")
  expect_snapshot(predict(fit, as.matrix(d[c("x", "exposure")])), error = TRUE)
  expect_error(act_lift(fit, as.list(d)), class = "zuactglm_error_data")
  expect_snapshot(act_lift(fit, as.list(d)), error = TRUE)
  expect_error(act_compare(fit, fit, d[0, ]), class = "zuactglm_error_data")
  expect_snapshot(act_compare(fit, fit, d[0, ]), error = TRUE)
  # A fit that carries no environment to find its data in needs data =.
  bare <- fit
  bare$call_env <- NULL
  expect_error(act_refit(bare), class = "zuactglm_error_data")
  expect_snapshot(act_refit(bare), error = TRUE)
  expect_equal(act_refit(bare, data = d)$coefficients, act_refit(fit)$coefficients)
})

test_that("act_relativities() refuses a term that is neither a name nor an index of a level term (#89)", {
  withr::local_seed(89)
  d <- pricing_fixture()
  d$x <- stats::rnorm(nrow(d))
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                 offset = log(exposure), data = d)
  expect_error(act_relativities(fit, TRUE), class = "zuactglm_error_data")
  expect_snapshot(act_relativities(fit, TRUE), error = TRUE)
  expect_error(act_relativities(fit, 1.5), class = "zuactglm_error_data")
  expect_snapshot(act_relativities(fit, 1.5), error = TRUE)
  expect_error(act_relativities(fit, 3L), class = "zuactglm_error_data")
  expect_snapshot(act_relativities(fit, 3L), error = TRUE)
  expect_error(act_relativities(fit, 2L), class = "zuactglm_error_data")
  expect_snapshot(act_relativities(fit, 2L), error = TRUE)
})

test_that("predict() refuses an interaction level the fit did not see (#89)", {
  d <- fit_fixture(200L, 89L)
  fit <- act_fit(y ~ t_inter(a, b), family = poisson(), offset = log(exposure), data = d)
  nd <- d[1:3, ]
  nd$b <- factor(c("A", "B", "Z"))
  expect_error(predict(fit, nd), class = "zuactglm_error_data")
  expect_snapshot(predict(fit, nd), error = TRUE)
})

test_that("act_tariff() refuses a path whose parent cannot be made (#89)", {
  fit <- tariff_fixture_fit()$fit
  dir <- withr::local_tempdir()
  blocker <- file.path(dir, "a-file")
  writeLines("x", blocker)
  expect_error(act_tariff(fit, file.path(blocker, "sub", "tariff")), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(fit, file.path(blocker, "sub", "tariff")),
                  error = TRUE, transform = scrub_tempdir)
  expect_identical(readLines(blocker), "x")
  # A parent that exists but cannot be written into (not as root, who can).
  skip_on_os("windows")
  locked <- file.path(dir, "locked")
  dir.create(locked)
  Sys.chmod(locked, "0555")
  withr::defer(Sys.chmod(locked, "0755"))
  skip_if(file.access(locked, 2L) == 0L, "the directory stays writable (running as root)")
  expect_error(act_tariff(fit, file.path(locked, "tariff")), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(fit, file.path(locked, "tariff")),
                  error = TRUE, transform = scrub_tempdir)
  expect_identical(list.files(locked, all.files = TRUE, no.. = TRUE), character(0))
})

test_that("a tariff leaves out a numeric term the lasso dropped (#89)", {
  d <- pricing_fixture()
  withr::local_seed(89)
  d$x <- stats::rnorm(nrow(d))
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 50)
  expect_identical(unname(coef(fit)[["x"]]), 0)
  out <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit, out)
  expect_setequal(list.files(out), c("tariff.json", "base_rate.csv", "tariff_1_a.csv"))
})

test_that("a character column is a factor of its sorted values, as glm() reads it (#89)", {
  d <- fit_fixture(300L, 89L)
  d$ch <- as.character(d$a)
  fit <- act_fit(y ~ t_nominal(ch) + t_linear(x), family = poisson(), offset = log(exposure),
                 data = d)
  ref <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(), offset = log(exposure),
                 data = d)
  expect_identical(fit$structure[[1]]$levels, sort(unique(d$ch)))
  expect_identical(unname(coef(fit)), unname(coef(ref)))
  g <- glm_tight(y ~ relevel(factor(ch), fit$structure[[1]]$base) + x, family = poisson(),
                 offset = log(exposure), data = d)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
})

test_that("a formula without an environment is evaluated in the caller's frame (#89)", {
  d <- fit_fixture(200L, 89L)
  form <- y ~ t_nominal(a) + t_linear(x)
  bare <- form
  environment(bare) <- NULL
  fit <- act_fit(bare, family = poisson(), offset = log(exposure), data = d)
  expect_identical(coef(fit), coef(act_fit(form, family = poisson(), offset = log(exposure),
                                           data = d)))
})
