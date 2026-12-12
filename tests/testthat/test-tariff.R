# Stage 7: act_tariff() — CSV tables plus the JSON provenance document (§6.8).

test_that("CSV tables round-trip hex-exact through utils::read.csv", {
  f <- tariff_fixture_fit()
  dir <- tempfile("tariff")
  act_tariff(f$fit, dir)
  csvs <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  expect_setequal(basename(csvs), c("tariff_a.csv", "tariff_b.csv", "base_rate.csv"))
  for (v in c("a", "b")) {
    rel <- act_relativities(f$fit, v)
    csv <- utils::read.csv(file.path(dir, paste0("tariff_", v, ".csv")))
    expect_identical(csv$relativity, rel$relativity) # hex-exact doubles
    expect_identical(csv$level, rel$level)
    expect_identical(csv$variable, rel$variable)
    expect_identical(csv$se, rel$se)
    expect_identical(csv$merged_with_base, rel$merged_with_base)
  }
  rf <- act_refit(f$fit)
  base <- utils::read.csv(file.path(dir, "base_rate.csv"))
  expect_identical(base$base_rate, rf$fit$family$linkinv(rf$coefficients[["(Intercept)"]]))
})

test_that("JSON document round-trips via zujson; hash recomputed from coefficients", {
  skip_if_not_installed("zujson")
  f <- tariff_fixture_fit()
  dir <- tempfile("tariff")
  act_tariff(f$fit, dir)
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  rf <- act_refit(f$fit)
  expect_equal(doc$package, "zuactglm")
  expect_equal(doc$version, as.character(utils::packageVersion("zuactglm")))
  expect_equal(doc$family, f$fit$family$family)
  expect_equal(doc$formula, deparse(f$fit$call$formula))
  expect_equal(doc$lambda, f$fit$lambda)
  expect_equal(doc$nrow, nrow(f$d))
  expect_equal(doc$exposure, sum(f$d$exposure))
  expect_equal(doc$base_rate, rf$fit$family$linkinv(rf$coefficients[["(Intercept)"]]))
  # the tables read back equal act_relativities()
  for (v in c("a", "b")) {
    rel <- act_relativities(f$fit, v)
    tab <- doc$tables[[v]]
    expect_equal(vapply(tab, function(r) r$level, character(1)), rel$level)
    expect_equal(vapply(tab, function(r) r$relativity, numeric(1)), rel$relativity)
  }
  # the hash equals the hash recomputed from the exported coefficients
  expect_equal(doc$coefficient_hash, hash_coef_vec(rf$coefficients))
  coefs <- vapply(names(rf$coefficients), function(nm) doc$coefficients[[nm]], numeric(1))
  expect_equal(unname(coefs), unname(rf$coefficients))
  expect_equal(doc$coefficient_hash, hash_coef_vec(coefs))
})

test_that("pricing from the exported tables alone equals predict(type = \"response\")", {
  f <- tariff_fixture_fit()
  dir <- tempfile("tariff")
  act_tariff(f$fit, dir)
  base <- utils::read.csv(file.path(dir, "base_rate.csv"))$base_rate
  ta <- utils::read.csv(file.path(dir, "tariff_a.csv"))
  tb <- utils::read.csv(file.path(dir, "tariff_b.csv"))
  rate <- base *
    ta$relativity[match(as.character(f$d$a), ta$level)] *
    tb$relativity[match(as.character(f$d$b), tb$level)]
  rf <- act_refit(f$fit)
  expect_equal(rate, predict(rf$fit, f$d, type = "response"), tolerance = 1e-10)
})

test_that("act_tariff validates its arguments", {
  f <- tariff_fixture_fit()
  expect_error(act_tariff(list(), tempfile("t")), class = "zuactglm_error_data")
  expect_error(act_tariff(f$fit, c(tempfile("t"), tempfile("t"))),
               class = "zuactglm_error_data")
})
