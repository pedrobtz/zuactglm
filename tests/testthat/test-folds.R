# Stage 5: act_folds() — group-pure, order-independent, deterministic folds.

test_that("all rows of a group share a fold", {
  withr::local_seed(1)
  g <- rep(paste0("policy-", 1:40), each = 5)
  f <- act_folds(g, k = 5L)
  expect_true(all(tapply(f, g, function(x) length(unique(x))) == 1L))
  expect_setequal(unique(f), 1:5)
})

test_that("fold assignment is unchanged by row order and is a pure function of the key", {
  withr::local_seed(2)
  g <- sample(paste0("k", 1:100), 300, replace = TRUE)
  x <- rnorm(300)
  f1 <- act_folds(g, 7L)
  o <- order(x)
  f2 <- act_folds(g[o], 7L)
  expect_identical(f2, f1[o])
  expect_identical(act_folds(g, 7L), f1) # same call, same answer
})

test_that("fixed keys give fixed folds", {
  keys <- c("alpha", "bravo", "charlie", "delta", "echo")
  expect_identical(act_folds(keys, 3L), vapply(keys, fold_ref, 0L, k = 3L, USE.NAMES = FALSE))
  expect_identical(act_folds(keys, 3L), c(1L, 1L, 1L, 1L, 3L))
})

test_that("a fold is the xor-folded FNV-1a-64 of the key's canonical text (#107)", {
  withr::local_seed(107)
  keys <- c(sprintf("policy-%d", sample(1e6, 40)), "", "\u00e9t\u00e9", "a b", "NA")
  for (k in c(2L, 5L, 10L, 31L, 64L))
    expect_identical(act_folds(keys, k), vapply(keys, fold_ref, 0L, k = k, USE.NAMES = FALSE),
                     label = sprintf("k = %d", k))
  # A number's key is its 17-significant-digit text, whatever its storage
  # type: 1e5 as a double is the integer 100000, and -0 is 0.
  ids <- seq(100000L, 1000000L, by = 1000L)
  expect_identical(act_folds(as.double(ids), 10L), act_folds(ids, 10L))
  expect_identical(act_folds(as.double(ids), 10L),
                   vapply(sprintf("%.17g", as.double(ids)), fold_ref, 0L, k = 10L,
                          USE.NAMES = FALSE))
  expect_identical(act_folds(c(-0, 0, 0.1), 7L),
                   vapply(c("0", "0", "0.10000000000000001"), fold_ref, 0L, k = 7L,
                          USE.NAMES = FALSE))
  # A factor's key is its label, a character key its text in any encoding.
  f <- factor(c("b", "a", "b"))
  expect_identical(act_folds(f, 5L), act_folds(c("b", "a", "b"), 5L))
  utf8 <- "\u00e9t\u00e9"
  latin1 <- iconv(utf8, "UTF-8", "latin1")
  Encoding(latin1) <- "latin1"
  expect_false(identical(charToRaw(latin1), charToRaw(utf8)))
  expect_identical(act_folds(latin1, 31L), act_folds(utf8, 31L))
})

test_that("short numeric keys fill every fold, 31 included (#107)", {
  # A polynomial hash with multiplier 31 put 1:20000 in 10 of 31 folds.
  # Oracle: the fold sizes of a uniform assignment, by a chi-squared test.
  for (k in c(2L, 8L, 10L, 31L)) {
    sizes <- tabulate(act_folds(1:20000, k), nbins = k)
    expect_true(all(sizes > 0L), label = sprintf("k = %d", k))
    expect_gt(stats::chisq.test(sizes)$p.value, 1e-3, label = sprintf("k = %d", k))
  }
})

test_that("bad k is refused", {
  expect_error(act_folds(c("a", "b"), k = 1L), class = "zuactglm_error_data")
  expect_error(act_folds(c("a", "b"), k = 2.5), class = "zuactglm_error_data")
  expect_error(act_folds(character(0), k = 2L), class = "zuactglm_error_data")
})
