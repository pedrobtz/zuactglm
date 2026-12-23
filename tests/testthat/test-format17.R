# Doubles as "%.17g" text (#141); the oracle is helper-format17.R's.

test_that("doubles become the C library's %.17g text (#141)", {
  k <- known_doubles()
  x <- from_bits(k$bits)
  expect_identical(act_format17(x), k$text)
  expect_identical(
    act_format17(c(NA, NaN, Inf, -Inf, -0, 0)),
    c("NA", "NaN", "Inf", "-Inf", "-0", "0")
  )
})

test_that("the tariff JSON and CSV write each double's %.17g text (#141)", {
  k <- known_doubles()
  x <- from_bits(k$bits)
  got <- vapply(as.list(x), act_json_serialize, character(1))
  expect_identical(got, k$text)
  path <- file.path(withr::local_tempdir(), "x.csv")
  act_write_csv(data.frame(v = x), path)
  expect_identical(readLines(path), c("v", k$text))
})

test_that("a double's fold is that of its %.17g text (#141)", {
  k <- known_doubles()
  x <- from_bits(k$bits)
  expect_identical(act_folds(x, k = 7L), act_folds(k$text, k = 7L))
})

test_that("the known doubles read back through zujson bit for bit (#141)", {
  skip_if_not_installed("zujson")
  k <- known_doubles()
  x <- from_bits(k$bits)
  path <- file.path(withr::local_tempdir(), "x.json")
  writeLines(act_json_serialize(as.list(x)), path)
  back <- as.numeric(unlist(zujson::json_parse_file(path)))
  expect_identical(back, x)
})
