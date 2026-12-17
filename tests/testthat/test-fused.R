# Stage 4: t_fused() split coding, monotone bounds and act_groups().

test_that("split coding with penalty off matches glm() on the factor", {
  d <- fused_fixture()
  f <- act_fit(y ~ t_fused(f) + t_linear(x), family = poisson(),
               offset = log(exposure), data = d)
  g <- glm_tight(y ~ f + x, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f, d)),
               unname(g$linear.predictors) - log(d$exposure), tolerance = 1e-8)
})

test_that("monotone fused: relativities are monotone, KKT holds, ties reported", {
  withr::local_seed(13)
  d <- fused_fixture()
  # Noise-only factor: with a lasso the monotone fit ties adjacent levels.
  d$y <- rpois(nrow(d), 1.5)
  f <- act_fit(y ~ t_fused(f, monotone = "increasing"), family = poisson(),
               offset = log(exposure), data = d, lambda = 0.5)
  coefs <- fused_level_coefs(f)
  expect_true(all(diff(coefs) >= -1e-10), label = "relativities non-decreasing")
  expect_kkt(f)
  g <- act_groups(f)
  expect_length(g, 1L)
  tab <- g[[1]]
  expect_true(any(tab$type == "constraint"), label = "a constraint tie is reported")
  # A tied level shares a group with its neighbour toward the base.
  p <- match(f$structure[[1]]$base, tab$level)
  q <- seq_len(nrow(tab))
  nb <- ifelse(q > p, q - 1L, q + 1L)
  tied <- tab$type == "constraint"
  expect_true(all(tab$group[tied] == tab$group[nb[tied]]),
              label = "tied levels share a group")
})

test_that("lasso merges are shown apart from constraint ties", {
  withr::local_seed(35)
  d <- fused_fixture()
  d$y <- rpois(nrow(d), 1.5) # no real level effect: large lambda fuses levels
  f <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure),
               data = d, lambda = 5)
  g <- act_groups(f)[[1]]
  expect_true(any(g$type == "lasso"), label = "lasso merges happened")
  expect_false(any(g$type == "constraint"), label = "no monotone bound, so no constraint ties")
  expect_lt(length(unique(g$group)), nrow(g), label = "at least two levels merged")
  expect_kkt(f)
})

test_that("decreasing monotone bounds the other way", {
  withr::local_seed(47)
  d <- fused_fixture()
  d$y <- rpois(nrow(d), 1.5)
  f <- act_fit(y ~ t_fused(f, monotone = "decreasing"), family = poisson(),
               offset = log(exposure), data = d, lambda = 0.5)
  coefs <- fused_level_coefs(f)
  expect_true(all(diff(coefs) <= 1e-10), label = "relativities non-increasing")
  expect_kkt(f)
})

test_that("the fused chain follows level order whatever the base (#24)", {
  d <- fused_midbase_fixture()
  for (lam in c(10, 40, 80)) {
    mid <- act_fit(y ~ t_fused(f), family = poisson(), offset = log(exposure),
                   data = d, lambda = lam)
    expect_equal(mid$structure[[1]]$base, "c")
    first <- act_fit(y ~ t_fused(f, base = "a"), family = poisson(),
                     offset = log(exposure), data = d, lambda = lam)
    # The penalty is on adjacent differences, so the base only relabels the
    # intercept: the fitted rates agree.
    expect_equal(predict(mid, d, type = "response"),
                 predict(first, d, type = "response"), tolerance = 1e-6)
    tab <- act_groups(mid)[[1]]
    expect_equal(tab$level, levels(d$f)) # rows in level order
    expect_true(groups_contiguous(tab, levels(d$f)), label = "merges are adjacent")
    expect_kkt(mid)
  }
})

test_that("monotone fused with a mid-order base is monotone in level order (#24)", {
  d <- fused_midbase_fixture()
  for (dir in c("increasing", "decreasing")) {
    f <- act_fit(y ~ t_fused(f, monotone = dir), family = poisson(),
                 offset = log(exposure), data = d, lambda = 1)
    beta <- fused_level_coefs(f)
    if (dir == "increasing") expect_true(all(diff(beta) >= -1e-10))
    else expect_true(all(diff(beta) <= 1e-10))
    expect_kkt(f)
    first <- act_fit(y ~ t_fused(f, monotone = dir, base = "a"), family = poisson(),
                     offset = log(exposure), data = d, lambda = 1)
    expect_equal(predict(f, d, type = "response"),
                 predict(first, d, type = "response"), tolerance = 1e-6)
  }
})

test_that("t_fused() refuses a character vector, whose chain would be alphabetical (#105)", {
  withr::local_seed(105)
  bands <- c("5-10", "10-20", "20-30")
  d <- data.frame(b = sample(bands, 300, TRUE), stringsAsFactors = FALSE)
  d$y <- rpois(300, exp(0.2 * match(d$b, bands)))
  # factor() would sort the bands as 10-20, 20-30, 5-10 and fuse 5-10 with
  # 20-30, which are not adjacent.
  expect_identical(levels(factor(d$b)), c("10-20", "20-30", "5-10"))
  err <- expect_error(act_fit(y ~ t_fused(b), poisson(), data = d, lambda = 1),
                      class = "zuactglm_error_data")
  expect_match(conditionMessage(err), "t_fused(b)", fixed = TRUE)
  # A factor declares the order, and its chain is that order.
  d$b <- factor(d$b, levels = bands)
  fit <- act_fit(y ~ t_fused(b), poisson(), data = d, lambda = 1)
  expect_identical(act_groups(fit)[[1]]$level, bands)
  # predict() scores a character column against the fit's declared levels.
  nd <- data.frame(b = bands, stringsAsFactors = FALSE)
  expect_identical(predict(fit, nd), predict(fit, data.frame(b = factor(bands, levels = bands))))
  # t_nominal() has no chain, so a character vector stays accepted there.
  expect_s3_class(act_fit(y ~ t_nominal(b), poisson(),
                          data = transform(d, b = as.character(b))), "act_fit")
})

test_that("act_groups() names its tables by term label, in formula order (#95)", {
  withr::local_seed(95)
  n <- 3000L
  lv <- paste0("b", 1:5)
  d <- data.frame(f1 = factor(sample(lv, n, TRUE), lv, ordered = TRUE),
                  f2 = factor(sample(lv, n, TRUE), lv, ordered = TRUE),
                  r = factor(sample(c("n", "s", "e"), n, TRUE)),
                  x = stats::runif(n), z = stats::runif(n))
  d$y <- stats::rpois(n, exp(-1 + 0.1 * as.integer(d$f1) + 0.5 * d$z))
  # Two fused terms around a nominal term and a spline without a bound,
  # which have no table, and a monotone spline after them.
  fit <- act_fit(y ~ t_fused(f1, monotone = "increasing") + t_nominal(r) + t_spline(x) +
                   t_fused(f2) + t_spline(z, monotone = "increasing"),
                 family = poisson(), data = d, lambda = 2)
  g <- act_groups(fit)
  expect_identical(names(g), c("f1", "f2", "z"))
  for (nm in names(g)) expect_true(all(g[[nm]]$term == nm), label = nm)
  expect_true("first_diff" %in% names(g$z))
  expect_identical(g$f1$level, lv)
  # A fit with neither has an empty named list.
  none <- act_groups(act_fit(y ~ t_nominal(r), family = poisson(), data = d))
  expect_identical(none, stats::setNames(list(), character(0)))
})
