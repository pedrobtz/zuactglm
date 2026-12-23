# Stage 7: act_tariff() — CSV tables plus the JSON provenance document (§6.8).

test_that("CSV tables hold the 17-significant-digit text of each double (#12)", {
  f <- tariff_fixture_fit()
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(f$fit, dir)
  csvs <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  expect_setequal(basename(csvs), c("tariff_1_a.csv", "tariff_2_b.csv", "base_rate.csv"))
  tables <- tariff_fixture_tables(f$fit)
  for (nm in names(tables)) {
    want <- tables[[nm]]
    txt <- utils::read.csv(file.path(dir, nm), colClasses = "character")
    csv <- utils::read.csv(file.path(dir, nm))
    for (col in intersect(c("relativity", "se", "base_rate"), names(want))) {
      lab <- paste(nm, col)
      # The reference "%.17g" of helper-format17.R: R's sprintf() is not
      # exact on Windows arm64 (#141).
      expect_identical(txt[[col]], fmt17_ref(want[[col]]), label = lab)
      # R's reader gives the doubles back exactly only where its long double
      # has a 64-bit mantissa; elsewhere (no long double, arm64 macOS,
      # valgrind) it can be one ulp off. The exact round trip on every
      # platform is the next test's.
      if (r_parses_17_digits_exactly())
        expect_identical(csv[[col]], want[[col]], label = lab)
      else
        expect_equal(csv[[col]], want[[col]], tolerance = 2 * .Machine$double.eps,
                     label = lab)
    }
    if (nm != "base_rate.csv") {
      expect_identical(csv$level, want$level)
      expect_identical(csv$variable, want$variable)
      expect_identical(csv$merged_with_base, want$merged_with_base)
    }
  }
})

test_that("CSV numbers parse back hex-exact with a correctly rounded reader (#12)", {
  skip_if_not_installed("zujson")
  f <- tariff_fixture_fit()
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(f$fit, dir)
  tables <- tariff_fixture_tables(f$fit)
  for (nm in names(tables)) {
    want <- tables[[nm]]
    txt <- utils::read.csv(file.path(dir, nm), colClasses = "character")
    for (col in intersect(c("relativity", "se", "base_rate"), names(want)))
      expect_identical(parse_dbl_exact(txt[[col]]), want[[col]], label = paste(nm, col))
  }
})

test_that("the exact-parse helpers agree with the platform's parser (#12)", {
  skip_if_not_installed("zujson")
  withr::local_seed(12)
  x <- c(runif(5000, 0.5, 2), exp(rnorm(5000, sd = 3)), 1, 0, -0.25)
  # The package's "%.17g" text, which test-format17.R checks against a
  # reference; R's sprintf() is not exact on Windows arm64 (#141).
  txt <- act_format17(x)
  # The reference reader is exact for every double, whatever the platform.
  expect_identical(parse_dbl_exact(txt), x)
  # R's reader is exact where the helper says so, and where it says not, it
  # does misread some of these: the helper does not turn an exact check into
  # a tolerance on a platform that would pass it.
  r <- as.numeric(txt)
  if (r_parses_17_digits_exactly()) {
    expect_identical(r, x)
  } else {
    expect_gt(sum(r != x), 0L)
    expect_lte(max(abs(r - x) / abs(x), na.rm = TRUE), 2 * .Machine$double.eps)
  }
})

test_that("JSON document round-trips via zujson; hash recomputed from coefficients", {
  skip_if_not_installed("zujson")
  f <- tariff_fixture_fit()
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(f$fit, dir)
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  rf <- act_refit(f$fit)
  expect_equal(doc$package, "zuactglm")
  expect_equal(doc$version, as.character(utils::packageVersion("zuactglm")))
  expect_equal(doc$family, f$fit$family$family)
  expect_equal(doc$formula, paste(deparse(pricing_form), collapse = " "))
  expect_identical(doc$lambda, f$fit$lambda)
  expect_equal(doc$nrow, nrow(f$d))
  expect_equal(doc$exposure, sum(f$d$exposure))
  expect_identical(doc$base_rate, rf$fit$family$linkinv(rf$coefficients[["(Intercept)"]]))
  # the tables read back equal act_relativities()
  for (v in c("a", "b")) {
    rel <- act_relativities(f$fit, v)
    tab <- doc$tables[[v]]
    expect_equal(vapply(tab, function(r) r$level, character(1)), rel$level)
    expect_identical(vapply(tab, function(r) r$relativity, numeric(1)), rel$relativity)
  }
  # the hash equals the hash recomputed from the exported coefficients
  expect_equal(doc$coefficient_hash, hash_coef_vec(rf$coefficients))
  coefs <- vapply(names(rf$coefficients), function(nm) doc$coefficients[[nm]], numeric(1))
  expect_identical(unname(coefs), unname(rf$coefficients))
  expect_equal(doc$coefficient_hash, hash_coef_vec(coefs))
  expect_identical(doc$scale, TRUE)
  # the term-to-file map and its rule (#62)
  expect_identical(vapply(doc$files, function(m) m$file, ""), c("tariff_1_a.csv", "tariff_2_b.csv"))
  expect_identical(vapply(doc$files, function(m) m$variable, ""), c("a", "b"))
  expect_equal(vapply(doc$files, function(m) m$term, 0), c(1, 2))
  expect_match(doc$file_naming, "tariff_<k>_<label>.csv", fixed = TRUE)
})

test_that("tariff.json records whether the penalty was scaled (#85)", {
  skip_if_not_installed("zujson")
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05, scale = FALSE)
  dir <- file.path(withr::local_tempdir(), "tariff")
  out <- act_tariff(fit, dir)
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  expect_identical(doc$scale, FALSE)
  expect_identical(out$document$scale, FALSE)
  # A fit saved before fit$scale existed was scaled.
  fit$scale <- NULL
  out <- file.path(withr::local_tempdir(), "tariff")
  expect_identical(act_tariff(fit, out)$document$scale, TRUE)
})

test_that("pricing from the exported tables alone equals predict(type = \"response\")", {
  f <- tariff_fixture_fit()
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(f$fit, dir)
  base <- utils::read.csv(file.path(dir, "base_rate.csv"))$base_rate
  ta <- utils::read.csv(file.path(dir, "tariff_1_a.csv"))
  tb <- utils::read.csv(file.path(dir, "tariff_2_b.csv"))
  rate <- base *
    ta$relativity[match(as.character(f$d$a), ta$level)] *
    tb$relativity[match(as.character(f$d$b), tb$level)]
  rf <- act_refit(f$fit)
  expect_equal(rate, predict(rf$fit, f$d, type = "response"), tolerance = 1e-10)
})

test_that("act_tariff validates its arguments", {
  f <- tariff_fixture_fit()
  tmp <- withr::local_tempdir()
  expect_error(act_tariff(list(), file.path(tmp, "t")), class = "zuactglm_error_data")
  expect_error(act_tariff(f$fit, file.path(tmp, c("t1", "t2"))),
               class = "zuactglm_error_data")
})

test_that("the JSON records the formula itself when it is passed as a variable (#27)", {
  skip_if_not_installed("zujson")
  d <- pricing_fixture()
  form <- pricing_form
  fit <- act_fit(form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit, dir)
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  expect_equal(doc$formula, paste(deparse(pricing_form), collapse = " "))
})

test_that("awkward level names round-trip through the JSON and the CSV (#27)", {
  skip_if_not_installed("zujson")
  lv <- c("plain", "com,ma", "quo\"te", "back\\slash", "café", " pad ", "NA ")
  withr::local_seed(4)
  n <- 800L
  d <- data.frame(a = factor(sample(lv, n, TRUE), levels = lv),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.3 * d$exposure)
  fit <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit, dir)
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  rel <- act_relativities(fit, "a")
  expect_identical(vapply(doc$tables$a, function(r) r$level, character(1)), rel$level)
  # The files hold UTF-8 bytes whatever the session's locale.
  for (nm in c("tariff_1_a.csv", "tariff.json")) {
    bytes <- readBin(file.path(dir, nm), "raw", 1e6)
    expect_length(grepRaw(as.raw(c(0xc3, 0xa9)), bytes), 1L)
  }
  csv <- utils::read.csv(file.path(dir, "tariff_1_a.csv"), encoding = "UTF-8")
  expect_identical(enc2utf8(csv$level), enc2utf8(rel$level))
  # The relativities sit in the right rows: exact through a correctly rounded
  # reader, as R's own can be one ulp off on some platforms (#12).
  txt <- utils::read.csv(file.path(dir, "tariff_1_a.csv"), encoding = "UTF-8",
                         colClasses = "character")
  expect_identical(parse_dbl_exact(txt$relativity), rel$relativity)
  expect_equal(csv$relativity, rel$relativity, tolerance = 2 * .Machine$double.eps)
})

test_that("the export is byte-identical in a hostile session (#27)", {
  f <- tariff_fixture_fit()
  d1 <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(f$fit, d1)
  d2 <- file.path(withr::local_tempdir(), "tariff")
  local({
    withr::local_options(OutDec = ",", scipen = -5, digits = 3)
    act_tariff(f$fit, d2)
  })
  for (nm in list.files(d1))
    expect_identical(readBin(file.path(d2, nm), "raw", 1e6),
                     readBin(file.path(d1, nm), "raw", 1e6), label = nm)
})

test_that("level names with control characters are refused (#27)", {
  withr::local_seed(4)
  d <- data.frame(a = factor(sample(c("x", "new\nline"), 200, TRUE)),
                  exposure = runif(200, 0.5, 1))
  d$y <- rpois(200, 0.3 * d$exposure)
  fit <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  dir <- file.path(withr::local_tempdir(), "tariff")
  expect_error(act_tariff(fit, dir), class = "zuactglm_error_data")
  expect_false(file.exists(file.path(dir, "tariff.json"))) # nothing written
})

test_that("the JSON writer escapes every control character (#27)", {
  skip_if_not_installed("zujson")
  s <- paste0("a", paste(intToUtf8(1:31, multiple = TRUE), collapse = ""), "\"\\é")
  json <- act_json_serialize(list(s = s))
  expect_identical(zujson::json_parse(json)$s, enc2utf8(s))
})

test_that("non-finite numbers are written as JSON null (#27)", {
  expect_identical(act_json_serialize(list(a = Inf, b = -Inf, c = NaN, d = 1.5)),
                   "{\"a\":null,\"b\":null,\"c\":null,\"d\":1.5}")
})

test_that("the coefficient hash is FNV-1a-64, checked on published vectors (#28)", {
  # FNV test vectors (Fowler, Noll, Vo; draft-eastlake-fnv)
  input <- c("", "a", "foobar")
  want <- c("cbf29ce484222325", "af63dc4c8601ec8c", "85944171f73967e8")
  for (i in seq_along(input)) {
    expect_identical(act_fnv1a64(charToRaw(input[i])), want[i], label = input[i])
    expect_identical(fnv1a64_ref(charToRaw(input[i])), want[i], label = input[i])
  }
  x <- c(`(Intercept)` = -1.25, `a b` = 0.1, `a c` = 1e-300)
  expect_identical(act_coef_hash(x), hash_coef_vec(x))
  expect_false(act_coef_hash(x) == act_coef_hash(rev(x))) # order matters
})

test_that("act_tariff refuses what the tables cannot price (#26)", {
  withr::local_seed(6)
  n <- 400L
  d <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE)),
                  b = factor(sample(c("u", "v"), n, TRUE)),
                  x = rnorm(n), exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.3 * d$exposure)
  d$yy <- 5 + d$x + rnorm(n)
  refused <- list(
    linear = act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                     offset = log(exposure), data = d, lambda = 0),
    spline = act_fit(y ~ t_nominal(a) + t_spline(x), family = poisson(),
                     offset = log(exposure), data = d, lambda = 0),
    inter = act_fit(y ~ t_nominal(a) + t_inter(a, b), family = poisson(),
                    offset = log(exposure), data = d, lambda = 0),
    identity = act_fit(yy ~ t_nominal(a), family = gaussian(), data = d, lambda = 0)
  )
  for (nm in names(refused)) {
    dir <- file.path(withr::local_tempdir(), "tariff")
    expect_error(act_tariff(refused[[nm]], dir), class = "zuactglm_error_data", label = nm)
    expect_false(dir.exists(dir), label = nm) # nothing written
  }
})

test_that("pricing from the tables of nominal and fused terms equals predict() (#26)", {
  d <- fused_midbase_fixture()
  withr::local_seed(2)
  d$b <- factor(sample(c("u", "v", "w"), nrow(d), TRUE, prob = c(.5, .25, .25)))
  eff <- c(a = 0.8, b = 0, c = 0, d = 0.4, e = 0.8)
  d$y <- rpois(nrow(d), 0.3 * d$exposure * exp(eff[as.character(d$f)] + 0.5 * (d$b == "w")))
  fit <- act_fit(y ~ t_fused(f) + t_nominal(b, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 20)
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit, dir)
  base <- utils::read.csv(file.path(dir, "base_rate.csv"))$base_rate
  tf <- utils::read.csv(file.path(dir, "tariff_1_f.csv"))
  tb <- utils::read.csv(file.path(dir, "tariff_2_b.csv"))
  rate <- base * tf$relativity[match(as.character(d$f), tf$level)] *
    tb$relativity[match(as.character(d$b), tb$level)]
  # oracle: glm() on the selected structure, fused groups collapsed and the
  # lasso-zeroed level of b merged with its base
  g <- act_groups(fit)[[1]]
  d$fg <- stats::relevel(factor(g$group[match(as.character(d$f), g$level)]),
                         ref = as.character(g$group[g$type == "base"]))
  zero <- setdiff(levels(d$b), fit$structure[[2]]$base)
  zero <- zero[abs(fit$coefficients[paste0("b ", zero)]) <= 1e-8]
  d$b2 <- as.character(d$b)
  d$b2[d$b2 %in% zero] <- fit$structure[[2]]$base
  d$b2 <- stats::relevel(factor(d$b2), ref = fit$structure[[2]]$base)
  ref <- glm_tight(y ~ fg + b2, family = poisson(), offset = log(exposure), data = d)
  expect_equal(rate, unname(fitted(ref)) / d$exposure, tolerance = 1e-8)
})

test_that("the recorded exposure comes from the offset, not the weights (#29)", {
  skip_if_not_installed("zujson")
  withr::local_seed(12)
  n <- 400L
  d <- data.frame(a = factor(sample(c("p", "q"), n, TRUE)),
                  exposure = runif(n, 0.2, 1), w = runif(n, 1, 3))
  d$y <- rpois(n, 0.3 * d$exposure)
  d$exposure[1:3] <- c(0, NA, Inf) # dropped rows carry no exposure
  by_offset <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                       weights = w, data = d, lambda = 0)
  doc <- act_tariff(by_offset, file.path(withr::local_tempdir(), "tariff"))$document
  expect_identical(doc$nrow, n - 3L)
  expect_equal(doc$exposure, sum(d$exposure[-(1:3)]), tolerance = 1e-14)
  no_offset <- act_fit(y ~ t_nominal(a), family = poisson(), weights = w,
                       data = d, lambda = 0)
  out <- file.path(withr::local_tempdir(), "tariff")
  expect_equal(act_tariff(no_offset, out)$document$exposure, n)
})

test_that("the tariff of a refit's fit has every raw level, as the fit's own (#79)", {
  withr::local_seed(11)
  n <- 4000L
  lv <- paste0("L", 1:6)
  d <- data.frame(a = factor(sample(lv, n, TRUE), levels = lv, ordered = TRUE),
                  b = factor(sample(c("p", "q", "r", "s"), n, TRUE)),
                  m = factor(sample(c("u", "v", "w"), n, TRUE), levels = c("u", "v", "w"),
                             ordered = TRUE))
  d$y <- rpois(n, exp(-1 + c(0, 0, 0.3, 0.3, 0.6, 0.6)[as.integer(d$a)] +
                        0.5 * (d$b == "p") + c(0, 0.2, 0.4)[as.integer(d$m)]))
  fit <- act_fit(y ~ t_fused(a) + t_nominal(b, penalty = "lasso", weight = 4) +
                   t_fused(m, monotone = "increasing", penalty = "none"),
                 family = poisson(), data = d, lambda = 5)
  # The selected structure merges levels of a and of b, so the refit's terms
  # carry level maps.
  expect_lt(length(unique(act_groups(fit)[[1]]$group)), 6L)
  expect_true(any(abs(fit$coefficients[paste0("b ", c("p", "q", "r", "s"))]) <= 1e-8,
                  na.rm = TRUE))
  rf <- act_refit(fit)
  for (v in c("a", "b", "m"))
    expect_identical(act_relativities(rf$fit, v), act_relativities(fit, v))
  out_fit <- withr::local_tempdir()
  out_rf <- withr::local_tempdir()
  act_tariff(fit, out_fit)
  act_tariff(rf$fit, out_rf)
  csv <- sort(grep("[.]csv$", list.files(out_fit), value = TRUE))
  expect_identical(sort(grep("[.]csv$", list.files(out_rf), value = TRUE)), csv)
  for (fl in csv) {
    a <- file.path(out_fit, fl)
    b <- file.path(out_rf, fl)
    expect_identical(readBin(b, "raw", file.size(b)), readBin(a, "raw", file.size(a)))
  }
  expect_identical(read.csv(file.path(out_rf, "tariff_1_a.csv"))$level, lv)
})

test_that("tariff file names are unique and portable, and tariff.json maps them (#62)", {
  withr::local_seed(62)
  n <- 3000L
  long <- strrep("premium_band_", 8L) # 104 characters
  d <- data.frame(Area = factor(sample(c("A", "B", "C"), n, TRUE)),
                  area = factor(sample(c("x", "y"), n, TRUE)),
                  g1 = sample(c("k", "m"), n, TRUE), g2 = sample(c("s", "t"), n, TRUE),
                  region = factor(sample(c("east", "west"), n, TRUE)),
                  CON = factor(sample(c("p", "q"), n, TRUE)))
  d[[long]] <- factor(sample(c("u", "v"), n, TRUE))
  d$y <- rpois(n, exp(-1 + 0.3 * (d$Area == "B") + 0.5 * (d$area == "y") +
                        0.2 * (d$region == "west")))
  form <- stats::as.formula(paste(
    "y ~ t_nominal(Area, penalty = \"lasso\") + t_nominal(area, penalty = \"lasso\") +",
    "t_nominal(paste(g1, g2, sep = \"/\")) + t_nominal(relevel(region, \"west\")) +",
    "t_nominal(CON) + t_nominal(", long, ")"))
  fit <- act_fit(form, family = poisson(), data = d, lambda = 1e-3)
  dir <- withr::local_tempdir()
  out <- act_tariff(fit, dir)
  on_disk <- list.files(dir)
  csv <- setdiff(on_disk, c("base_rate.csv", "tariff.json"))
  # One file per factor term, none lost to a case-insensitive filesystem.
  expect_length(csv, 6L)
  expect_identical(sort(on_disk), sort(basename(out$files)))
  expect_identical(anyDuplicated(tolower(on_disk)), 0L)
  # Portable bytes only, a bounded length, and a stem no Windows device name.
  expect_true(all(grepl("^[A-Za-z0-9_.-]+$", on_disk)))
  expect_true(all(nchar(on_disk, type = "bytes") <= 64L))
  dev <- "^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])$"
  expect_false(any(grepl(dev, sub("[.].*$", "", on_disk), ignore.case = TRUE)))
  # The documented rule, term by term.
  want <- c("tariff_1_Area.csv", "tariff_2_area.csv",
            "tariff_3_paste_g1__g2__sep_______.csv",
            "tariff_4_relevel_region___west__.csv", "tariff_5_CON.csv",
            paste0("tariff_6_", substr(long, 1L, 32L), ".csv"))
  expect_setequal(csv, want)
  # tariff.json maps each term to its file, and each file holds that term's
  # table.
  map <- out$document$files
  expect_identical(vapply(map, function(m) m$file, ""), want)
  expect_identical(vapply(map, function(m) m$term, 0L), 1:6)
  json <- readLines(file.path(dir, "tariff.json"), warn = FALSE)
  for (i in 1:6) {
    rel <- act_relativities(fit, i)
    expect_identical(map[[i]]$variable, rel$variable[1L])
    expect_true(grepl(paste0("\"file\":\"", want[i], "\""), json, fixed = TRUE))
    tab <- utils::read.csv(file.path(dir, want[i]), colClasses = c(level = "character"))
    expect_identical(tab$level, rel$level, label = want[i])
    expect_identical(tab$variable, rel$variable, label = want[i])
    expect_equal(tab$relativity, rel$relativity, tolerance = 2 * .Machine$double.eps,
                 label = want[i])
  }
  expect_true(grepl("\"file_naming\":", json, fixed = TRUE))
})

test_that("a tariff file name is built from the label's bytes, whatever the locale (#62)", {
  lab <- "caf\u00e9 / x"
  expect_identical(act_tariff_file(3L, lab), "tariff_3_caf_____x.csv")
  local({
    withr::local_locale(c(LC_CTYPE = "C", LC_COLLATE = "C"))
    withr::local_options(OutDec = ",", scipen = -5, digits = 3)
    expect_identical(act_tariff_file(3L, lab), "tariff_3_caf_____x.csv")
    expect_identical(act_tariff_file(100000L, "a"), "tariff_100000_a.csv")
  })
})

test_that("a second export into a tariff's directory leaves only its own files (#80)", {
  withr::local_seed(80)
  n <- 3000L
  d <- data.frame(zone = factor(sample(c("A", "B", "C"), n, TRUE)),
                  fuel = factor(sample(c("x", "y"), n, TRUE)))
  d$y <- rpois(n, exp(-1 + 0.3 * (d$zone == "B") + 0.5 * (d$fuel == "y")))
  fit1 <- act_fit(y ~ t_nominal(zone, penalty = "lasso") + t_nominal(fuel, penalty = "lasso"),
                  poisson(), data = d, lambda = 1e-3)
  fit2 <- act_fit(y ~ t_nominal(zone, penalty = "lasso"), poisson(), data = d, lambda = 1e-3)
  parent <- withr::local_tempdir()
  out <- file.path(parent, "tariff")
  act_tariff(fit1, out)
  expect_setequal(list.files(out), c("tariff_1_zone.csv", "tariff_2_fuel.csv",
                                     "base_rate.csv", "tariff.json"))
  act_tariff(fit2, out)
  # Exactly the second export's files, byte for byte, and nothing left in
  # the parent beside the tariff.
  fresh <- file.path(parent, "fresh")
  act_tariff(fit2, fresh)
  expect_identical(dir_snapshot(out), dir_snapshot(fresh))
  expect_setequal(names(dir_snapshot(out)), c("tariff_1_zone.csv", "base_rate.csv", "tariff.json"))
  expect_setequal(list.files(parent, all.files = TRUE, no.. = TRUE), c("tariff", "fresh"))
  # An existing empty directory is written into.
  empty <- file.path(parent, "empty")
  dir.create(empty)
  act_tariff(fit2, empty)
  expect_identical(dir_snapshot(empty), dir_snapshot(fresh))
})

test_that("a directory that is not a previous tariff is refused and left untouched (#80)", {
  f <- tariff_fixture_fit()
  parent <- withr::local_tempdir()
  # Someone else's files.
  other <- file.path(parent, "other")
  dir.create(other)
  writeLines("keep me", file.path(other, "notes.txt"))
  before <- dir_snapshot(other)
  expect_error(act_tariff(f$fit, other), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(f$fit, other), error = TRUE, transform = scrub_tempdir)
  expect_identical(dir_snapshot(other), before)
  # A previous tariff with a file added beside it.
  mixed <- file.path(parent, "mixed")
  act_tariff(f$fit, mixed)
  writeLines("keep me", file.path(mixed, "notes.txt"))
  before <- dir_snapshot(mixed)
  expect_error(act_tariff(f$fit, mixed), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(f$fit, mixed), error = TRUE, transform = scrub_tempdir)
  expect_identical(dir_snapshot(mixed), before)
  # A tariff.json that zuactglm did not write.
  foreign <- file.path(parent, "foreign")
  dir.create(foreign)
  writeLines("{}", file.path(foreign, "tariff.json"))
  writeLines("x", file.path(foreign, "base_rate.csv"))
  before <- dir_snapshot(foreign)
  expect_error(act_tariff(f$fit, foreign), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(f$fit, foreign), error = TRUE, transform = scrub_tempdir)
  expect_identical(dir_snapshot(foreign), before)
  # A file where the directory should be.
  file <- file.path(parent, "file")
  writeLines("x", file)
  expect_error(act_tariff(f$fit, file), class = "zuactglm_error_data")
  expect_identical(readLines(file), "x")
  expect_setequal(list.files(parent, all.files = TRUE, no.. = TRUE),
                  c("other", "mixed", "foreign", "file"))
})

test_that("a write failure part-way leaves the earlier export intact (#80)", {
  f <- tariff_fixture_fit()
  d <- pricing_fixture()
  fit2 <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                  data = d, lambda = 0)
  parent <- withr::local_tempdir()
  out <- file.path(parent, "tariff")
  act_tariff(f$fit, out)
  before <- dir_snapshot(out)
  real <- act_write_csv
  calls <- 0L
  local_mocked_bindings(act_write_csv = function(df, file) {
    calls <<- calls + 1L
    if (calls > 1L) stop("disk full")
    real(df, file)
  })
  expect_error(act_tariff(fit2, out), class = "zuactglm_error_data")
  expect_identical(calls, 2L) # one table written, then the failure
  expect_identical(dir_snapshot(out), before)
  expect_identical(list.files(parent, all.files = TRUE, no.. = TRUE), "tariff")
  # Into a directory that did not exist: nothing is left behind.
  calls <- 0L
  fresh <- file.path(parent, "fresh")
  expect_error(act_tariff(fit2, fresh), class = "zuactglm_error_data")
  expect_false(file.exists(fresh))
  expect_identical(list.files(parent, all.files = TRUE, no.. = TRUE), "tariff")
  # The wording of each refusal, the write failing on its second call again.
  calls <- 0L
  expect_snapshot(act_tariff(fit2, out), error = TRUE, transform = scrub_tempdir)
  calls <- 0L
  expect_snapshot(act_tariff(fit2, fresh), error = TRUE, transform = scrub_tempdir)
  expect_identical(dir_snapshot(out), before)
  expect_false(file.exists(fresh))
})

test_that("tables and empty_levels are JSON objects even when the tariff has none (#111)", {
  withr::local_seed(111)
  d <- data.frame(x = rnorm(300), exposure = runif(300, 0.5, 1))
  d$y <- rpois(300, d$exposure)
  # The lasso drops the only term, so the tariff is the base rate alone.
  fit <- act_fit(y ~ t_linear(x, penalty = "lasso"), poisson(), offset = log(exposure),
                 data = d, lambda = 1e3)
  expect_identical(unname(fit$coefficients[["x"]]), 0)
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit, dir)
  json <- readLines(file.path(dir, "tariff.json"), warn = FALSE)
  expect_match(json, "\"empty_levels\":{}", fixed = TRUE)
  expect_match(json, "\"tables\":{}", fixed = TRUE)
  expect_match(json, "\"files\":[]", fixed = TRUE)
  # With a table, both are objects keyed by the variable, as before.
  fit2 <- tariff_fixture_fit()$fit
  dir2 <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(fit2, dir2)
  json2 <- readLines(file.path(dir2, "tariff.json"), warn = FALSE)
  expect_match(json2, "\"empty_levels\":{\"a\":[],\"b\":[]}", fixed = TRUE)
  expect_match(json2, "\"tables\":{\"a\":[{", fixed = TRUE)
  # The serializer writes any named list as an object, an empty one too.
  expect_identical(zuactglm:::act_json_serialize(stats::setNames(list(), character(0))), "{}")
  expect_identical(zuactglm:::act_json_serialize(list()), "[]")
})

test_that("tariff.json records the link, the Tweedie power and how it was chosen (#109)", {
  skip_if_not_installed("zujson")
  withr::local_seed(109)
  n <- 600
  d <- data.frame(a = factor(sample(letters[1:3], n, TRUE)), exposure = runif(n, 0.5, 1))
  # Compound Poisson-gamma amounts: a Tweedie response with power in (1, 2).
  claims <- rpois(n, 0.8 * d$exposure * exp(0.3 * (d$a == "b")))
  d$y <- vapply(claims, function(m) sum(rgamma(m, shape = 2, rate = 2)), 0)
  chosen <- act_fit(y ~ t_nominal(a), act_tweedie(NULL), offset = log(exposure), data = d)
  dir <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(chosen, dir)
  doc <- zujson::json_parse_file(file.path(dir, "tariff.json"))
  expect_identical(doc$family, "Tweedie")
  expect_identical(doc$link, "log")
  expect_identical(doc$power, chosen$tweedie$power)
  expect_identical(doc$power, chosen$family$power)
  expect_identical(as.numeric(unlist(doc$tweedie$grid)), chosen$tweedie$grid)
  expect_identical(as.numeric(unlist(doc$tweedie$loglik)), chosen$tweedie$loglik)
  # A power given to act_tweedie() was not chosen: no profile.
  given <- act_fit(y ~ t_nominal(a), act_tweedie(1.5), offset = log(exposure), data = d)
  dir2 <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(given, dir2)
  json <- readLines(file.path(dir2, "tariff.json"), warn = FALSE)
  expect_match(json, "\"power\":1.5,", fixed = TRUE)
  expect_match(json, "\"tweedie\":null", fixed = TRUE)
  # A family without a power writes null for it, so the fields are always there.
  pois <- tariff_fixture_fit()$fit
  dir3 <- file.path(withr::local_tempdir(), "tariff")
  act_tariff(pois, dir3)
  json3 <- readLines(file.path(dir3, "tariff.json"), warn = FALSE)
  expect_match(json3, "\"family\":\"poisson\",\"link\":\"log\",\"power\":null,\"tweedie\":null",
               fixed = TRUE)
})
