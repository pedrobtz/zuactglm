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
  expect_identical(act_folds(keys, 3L), c(3L, 2L, 3L, 1L, 2L))
})

test_that("bad k is refused", {
  expect_error(act_folds(c("a", "b"), k = 1L), class = "zuactglm_error_data")
  expect_error(act_folds(c("a", "b"), k = 2.5), class = "zuactglm_error_data")
  expect_error(act_folds(character(0), k = 2L), class = "zuactglm_error_data")
})
