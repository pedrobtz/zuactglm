# The shuffled runner draws each file's test order from the global random
# stream (testthat's source_file() calls sample() on the file's top-level
# expressions), seeded once from ZUACTGLM_TEST_SEED by tools/ci-run-tests.R.
# A fixture or test that reseeds that stream with set.seed() fixes every
# later file's order whatever the seed, so every seed goes through
# withr::local_seed(), which restores the stream on exit; and a test file
# holds only test_that() calls, as a function it defined at top level could
# be shuffled after the tests that call it (#87). withr::local_seed()
# restores the stream from withr 3.0.3 on (r-lib/withr#286): before it, the
# restore was registered with on.exit() inside the deferred expression and,
# depending on R's version, never ran. The tests that check the stream is
# restored skip under an older withr, such as a container's preinstalled one,
# whose fixtures cannot restore it whatever they do.

test_that("every helper fixture leaves the global random stream as it found it (#87)", {
  skip_if(utils::packageVersion("withr") < "3.0.3", "withr::local_seed() restores from withr 3.0.3")
  files <- list.files(test_path(), pattern = "^helper-.*[.]R$", full.names = TRUE)
  fixtures <- character(0)
  for (f in files) for (e in as.list(parse(f, keep.source = FALSE))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")) &&
        grepl("_(fixture|inputs)$", as.character(e[[2]])))
      fixtures <- c(fixtures, as.character(e[[2]]))
  }
  # The seeded fixtures of every helper are found, not only the first.
  expect_true(all(c("fit_fixture", "fused_fixture", "path_fixture", "stream_fixture",
                    "pricing_fixture", "missing_fixture", "empty_fixture",
                    "family_inputs") %in% fixtures))
  withr::local_seed(87)
  for (nm in fixtures) {
    before <- get(".Random.seed", envir = globalenv())
    fx <- get(nm)
    # The deterministic accumulation fixtures take their row count; the eta
    # fixture's encoder takes the data eta_fixture() drew.
    need <- names(Filter(function(a) identical(a, quote(expr = )), formals(fx)))
    if (identical(need, "n")) fx(50L) else if (identical(need, "d")) fx(eta_fixture()) else fx()
    expect_identical(get(".Random.seed", envir = globalenv()), before, label = nm)
  }
  # The fitted fixture of the tariff tests draws through pricing_fixture().
  before <- get(".Random.seed", envir = globalenv())
  tariff_fixture_fit()
  expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("no helper or test file calls set.seed(), and test files hold only tests (#87)", {
  calls_set_seed <- function(e) {
    if (is.call(e)) {
      h <- e[[1]]
      if (identical(h, as.name("set.seed")) ||
          (is.call(h) && identical(h[[1]], as.name("::")) &&
           identical(h[[3]], as.name("set.seed")))) return(TRUE)
      return(any(vapply(as.list(e), calls_set_seed, TRUE)))
    }
    if (is.expression(e) || is.list(e)) return(any(vapply(as.list(e), calls_set_seed, TRUE)))
    FALSE
  }
  files <- list.files(test_path(), pattern = "^(helper|test)-.*[.]R$", full.names = TRUE)
  expect_gt(length(files), 20L)
  bad <- files[vapply(files, function(f) calls_set_seed(parse(f, keep.source = FALSE)), TRUE)]
  expect_identical(basename(bad), character(0))
  tests <- grep("/test-[^/]*$", files, value = TRUE)
  loose <- tests[vapply(tests, function(f) {
    !all(vapply(as.list(parse(f, keep.source = FALSE)), function(e)
      is.call(e) && identical(e[[1]], as.name("test_that")), TRUE))
  }, TRUE)]
  expect_identical(basename(loose), character(0))
})

test_that("a test that draws random numbers seeds them itself (#87)", {
  # Its draws would otherwise depend on the order the runner chose.
  rng <- c("rnorm", "runif", "rpois", "sample", "sample.int", "rgamma", "rbinom", "rexp",
           "rlnorm", "rtweedie_cpg")
  uses <- function(e, names) {
    if (!is.call(e)) return(FALSE)
    h <- e[[1]]
    hn <- if (is.name(h)) as.character(h)
          else if (is.call(h) && identical(h[[1]], as.name("::"))) as.character(h[[3]]) else ""
    if (hn %in% names) return(TRUE)
    any(vapply(as.list(e)[-1], function(x) !missing(x) && uses(x, names), TRUE))
  }
  files <- list.files(test_path(), pattern = "^test-.*[.]R$", full.names = TRUE)
  unseeded <- character(0)
  for (f in files) for (e in as.list(parse(f, keep.source = FALSE))) {
    if (!is.call(e) || !identical(e[[1]], as.name("test_that"))) next
    if (uses(e[[3]], rng) && !uses(e[[3]], c("local_seed", "with_seed")))
      unseeded <- c(unseeded, paste0(basename(f), ": ", e[[2]]))
  }
  expect_identical(unseeded, character(0))
})

test_that("the order the runner draws for a file depends on the seed (#87)", {
  skip_if(utils::packageVersion("withr") < "3.0.3", "withr::local_seed() restores from withr 3.0.3")
  # As source_file() shuffles a file of ten tests, after a fixture has run.
  order_at <- function(seed) {
    withr::local_seed(seed)
    fit_fixture()
    sample(10L)
  }
  expect_false(identical(order_at(3L), order_at(99L)))
  expect_identical(order_at(3L), order_at(3L))
})
