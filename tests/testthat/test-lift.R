# Stage 7: act_lift() (lift and double-lift) and act_gini() (§5.3), with
# exposure from the log offset or an explicit argument and the ordered
# Lorenz Gini of observed losses (#29).

test_that("lift and double lift match a hand-computed small example", {
  d <- data.frame(
    a = factor(c("x", "x", "y", "y", "z", "z")),
    exposure = c(1, 1, 1, 1, 2, 2),
    y = c(1, 0, 2, 1, 1, 3)
  )
  fit <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  L <- act_lift(fit, d, g = 2L)
  rate <- predict(fit, d, type = "response") # per unit of exposure
  e <- d$exposure                            # exp(offset), the default
  y <- d$y
  # hand computation: the three levels are three tied pairs, ranked 1-2,
  # 3-4 and 5-6 by rate; a pair goes wholly to the group of its middle row,
  # ceiling(2 * 2 / 6) = 1, then ceiling(4 * 2 / 6) = 2 and 2 (#81)
  o <- order(rate, decreasing = TRUE)
  g1 <- o[1:2]; g2 <- o[3:6]
  expect_identical(L$lift$n, c(2L, 4L))
  overall <- sum(y) / sum(e)
  expect_equal(L$lift$observed, c(sum(y[g1]), sum(y[g2])))
  expect_equal(L$lift$exposure, c(sum(e[g1]), sum(e[g2])))
  expect_equal(L$lift$lift,
               c((sum(y[g1]) / sum(e[g1])) / overall, (sum(y[g2]) / sum(e[g2])) / overall))
  # predicted counts include the offset: they sum to the observed total,
  # as the Poisson score equations of an unpenalised fit require
  expect_equal(L$lift$predicted, c(sum(rate[g1] * e[g1]), sum(rate[g2] * e[g2])))
  expect_equal(sum(L$lift$predicted), sum(y), tolerance = 1e-8)
  for (i in 1:2) for (lv in levels(d$a)) {
    idx <- which((seq_len(6L) %in% if (i == 1L) g1 else g2) & d$a == lv)
    if (sum(e[idx]) > 0)
      expect_equal(unname(L$double_lift[i, lv]), (sum(y[idx]) / sum(e[idx])) / overall)
  }
  expect_equal(dim(L$double_lift), c(2L, 3L))
})

test_that("lift and Gini equal a direct R implementation on random data", {
  d <- pricing_fixture(n = 300L, seed = 1234L)
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 0.05)
  rate <- predict(fit, d, type = "response")
  e <- d$exposure
  y <- d$y
  g <- 10L
  L <- act_lift(fit, d, g = g)
  exp_lift <- direct_lift(rate, y, e, rate * e, g)
  expect_equal(L$lift$n, exp_lift$n)
  expect_equal(L$lift$observed, exp_lift$observed)
  expect_equal(L$lift$exposure, exp_lift$exposure)
  expect_equal(L$lift$predicted, exp_lift$predicted, tolerance = 1e-12)
  expect_equal(L$lift$lift, exp_lift$lift, tolerance = 1e-12)
  expect_equal(act_gini(fit, d), direct_lorenz_gini(rate, y, e), tolerance = 1e-12)
  grp <- direct_lift_groups(rate, g)
  overall <- sum(y) / sum(e)
  for (i in seq_len(g)) for (lv in levels(d$a)) {
    idx <- which(grp == i & d$a == lv)
    if (sum(e[idx]) > 0)
      expect_equal(unname(L$double_lift[i, lv]), (sum(y[idx]) / sum(e[idx])) / overall,
                   tolerance = 1e-12)
  }
})

test_that("an explicit exposure equals the one the log offset implies", {
  d <- pricing_fixture(n = 300L, seed = 77L)
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 0.05)
  expect_identical(act_lift(fit, d, exposure = exposure), act_lift(fit, d))
  expect_identical(act_gini(fit, d, exposure = exposure), act_gini(fit, d))
  ex <- d$exposure # also from the calling frame
  expect_identical(act_gini(fit, d, exposure = ex), act_gini(fit, d))
})

test_that("weights are not exposure: without an offset each row counts 1", {
  d <- pricing_fixture(n = 300L, seed = 5L)
  fit <- act_fit(pricing_form, family = poisson(), weights = exposure,
                 data = d, lambda = 0)
  L <- act_lift(fit, d, g = 3L)
  expect_equal(L$lift$exposure, as.numeric(L$lift$n))
  rate <- predict(fit, d, type = "response")
  expect_equal(L$lift$predicted, direct_lift(rate, d$y, rep(1, 300), rate, 3L)$predicted,
               tolerance = 1e-12)
  expect_equal(act_gini(fit, d), direct_lorenz_gini(rate, d$y, rep(1, 300)),
               tolerance = 1e-12)
})

test_that("Gini matches literal hand-computed values", {
  # rates 1..4, losses 1..4, unit exposure: Lorenz points 0 .1 .3 .6 1,
  # area 0.375, Gini 1 - 2 * 0.375 = 0.25
  d <- data.frame(a = factor(c("p", "q", "r", "s")), y = c(1, 2, 3, 4))
  fit <- act_fit(y ~ t_nominal(a), family = gaussian(), data = d, lambda = 0)
  expect_equal(unname(predict(fit, d, type = "response")), 1:4, tolerance = 1e-10)
  expect_equal(act_gini(fit, d), 0.25, tolerance = 1e-10)
  # the same model on a holdout whose losses run the other way: -0.25
  holdout <- data.frame(a = d$a, y = c(4, 3, 2, 1))
  expect_equal(act_gini(fit, holdout), -0.25, tolerance = 1e-10)
  # rows tied on the prediction form one block: rates 1, 1, 2 with losses
  # 0, 2, 2 and exposures 1, 1, 2 give points (0, 0), (.5, .5), (1, 1), so 0
  # (either order of the tied pair alone would give +0.125 or -0.125)
  tied <- data.frame(a = factor(c("p", "p", "q")), y = c(0, 2, 2), e = c(1, 1, 2))
  fit2 <- act_fit(y ~ t_nominal(a), family = gaussian(), data = tied, lambda = 0)
  expect_equal(act_gini(fit2, tied, exposure = e), 0, tolerance = 1e-12)
})

test_that("the Gini reads the observed losses, not only the predictions", {
  d <- pricing_fixture(n = 400L, seed = 21L)
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  shuffled <- d
  withr::local_seed(3)
  shuffled$y <- sample(d$y)
  expect_false(isTRUE(all.equal(act_gini(fit, d), act_gini(fit, shuffled))))
  expect_gt(act_gini(fit, d), act_gini(fit, shuffled))
  # Each against the Lorenz curve written out from the same rates and the
  # losses each data set holds (#64).
  rate <- predict(fit, d, type = "response")
  expect_equal(act_gini(fit, d), direct_lorenz_gini(rate, d$y, d$exposure), tolerance = 1e-12)
  expect_equal(act_gini(fit, shuffled), direct_lorenz_gini(rate, shuffled$y, d$exposure),
               tolerance = 1e-12)
})

test_that("lift and Gini arguments are validated", {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  expect_error(act_lift(fit, d, g = 1L), class = "zuactglm_error_data")
  expect_error(act_lift(fit, d, g = nrow(d) + 1L), class = "zuactglm_error_data")
  expect_error(act_lift(list(), d), class = "zuactglm_error_data")
  expect_error(act_gini(list(), d), class = "zuactglm_error_data")
  expect_error(act_gini(fit, d[0, ]), class = "zuactglm_error_data")
  bad <- list(-d$exposure, d$exposure[-1], rep(NA_real_, nrow(d)),
              rep(0, nrow(d)), as.character(d$exposure))
  for (b in bad) {
    expect_error(act_gini(fit, d, exposure = b), class = "zuactglm_error_data")
    expect_error(act_lift(fit, d, exposure = b), class = "zuactglm_error_data")
  }
  nolosses <- d
  nolosses$y <- 0
  expect_error(act_gini(fit, nolosses), class = "zuactglm_error_data")
})

test_that("act_gini() scales to a large holdout (#29)", {
  withr::local_seed(8)
  n <- 100000L # pairwise n x n matrices would need 80 GB each
  d <- data.frame(a = factor(sample(letters[1:6], n, TRUE)),
                  exposure = runif(n, 0.2, 1))
  d$y <- rpois(n, 0.3 * d$exposure * exp(0.2 * as.integer(d$a)))
  fit <- act_fit(y ~ t_nominal(a), family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  rate <- predict(fit, d, type = "response")
  expect_equal(act_gini(fit, d), direct_lorenz_gini(rate, d$y, d$exposure),
               tolerance = 1e-10)
})

test_that("act_lift() and act_gini() accept a cbind() fit (#59)", {
  withr::local_seed(591)
  n <- 400L
  d <- data.frame(x = rnorm(n), a = factor(sample(letters[1:3], n, TRUE)))
  m <- rpois(n, 4) + 1
  d$s <- rbinom(n, m, plogis(-0.3 + 0.8 * d$x))
  d$fl <- m - d$s
  fit <- act_fit(cbind(s, fl) ~ t_nominal(a) + t_linear(x), family = binomial(), data = d)
  p <- predict(fit, d, type = "response")
  # A row's total is its successes, and its expected total the trials
  # times the predicted probability; each row counts 1 unless exposure =.
  L <- act_lift(fit, d, g = 5L)
  ref <- direct_lift(p, d$s, rep(1, n), m * p, 5L)
  for (col in c("n", "exposure", "observed", "predicted", "lift"))
    expect_equal(L$lift[[col]], ref[[col]], tolerance = 1e-12, label = col)
  # The logit score equations: the expected successes sum to the observed.
  expect_equal(sum(L$lift$predicted), sum(d$s), tolerance = 1e-8)
  expect_equal(act_gini(fit, d), direct_lorenz_gini(p, d$s, rep(1, n)), tolerance = 1e-12)
  # Per trial, with the trials as exposure.
  L_t <- act_lift(fit, d, g = 5L, exposure = s + fl)
  expect_equal(L_t$lift$lift, direct_lift(p, d$s, m, m * p, 5L)$lift, tolerance = 1e-12)
  expect_equal(act_gini(fit, d, exposure = s + fl), direct_lorenz_gini(p, d$s, m),
               tolerance = 1e-12)
})

test_that("an offset or weights of the wrong length is refused, never recycled (#73)", {
  d <- pricing_fixture(n = 300L, seed = 73L)
  expo <- d$exposure # outside the data: training length
  w <- rep(1, nrow(d))
  fit <- act_fit(pricing_form, family = poisson(), offset = log(expo), data = d,
                 lambda = 0.05)
  holdout <- d[101:250, ]
  expect_error(act_lift(fit, holdout, g = 5L), class = "zuactglm_error_data")
  expect_snapshot(act_lift(fit, holdout, g = 5L), error = TRUE)
  expect_error(act_gini(fit, holdout), class = "zuactglm_error_data")
  expect_snapshot(act_gini(fit, holdout), error = TRUE)
  expect_error(act_compare(fit, fit, holdout), class = "zuactglm_error_data")
  expect_snapshot(act_compare(fit, fit, holdout), error = TRUE)
  expect_error(act_refit(fit, data = holdout), class = "zuactglm_error_data")
  expect_snapshot(act_refit(fit, data = holdout), error = TRUE)
  # The weights of the wrong length, the offset in the data.
  fit_w <- act_fit(pricing_form, family = poisson(), offset = log(exposure), weights = w,
                   data = d, lambda = 0.05)
  expect_error(act_refit(fit_w, data = holdout), class = "zuactglm_error_data")
  expect_snapshot(act_refit(fit_w, data = holdout), error = TRUE)
  # A non-numeric offset is refused as act_fit() refuses it.
  d$off_chr <- as.character(log(d$exposure))
  fit_c <- act_fit(pricing_form, family = poisson(), offset = log(exposure), data = d,
                   lambda = 0.05)
  fit_c$call$offset <- quote(off_chr)
  expect_error(act_gini(fit_c, d), class = "zuactglm_error_data")
  expect_snapshot(act_gini(fit_c, d), error = TRUE)
  expect_error(act_refit(fit_c, data = d), class = "zuactglm_error_data")
  expect_snapshot(act_refit(fit_c, data = d), error = TRUE)
  # The right length still scores: the offset evaluated in the holdout.
  expect_type(act_gini(fit_w, holdout), "double")
  expect_s3_class(act_refit(fit_w, data = d), "act_refit")
})

test_that("tied predicted rates stay in one lift group, whatever the row order (#81)", {
  withr::local_seed(22)
  n <- 4000L
  # exp() gives the exposures full 53-bit mantissas: runif()'s 32-bit values
  # sum exactly in any order, which would hide an order-dependent sum.
  d <- data.frame(f = factor(sample(letters[1:3], n, TRUE)), e = exp(runif(n, -0.7, 0)))
  d$y <- rpois(n, d$e * exp(-1 + 0.4 * (d$f == "b")))
  fit <- act_fit(y ~ t_nominal(f), poisson(), data = d, offset = log(e))
  L <- act_lift(fit, d, g = 5L)
  # Permuting the rows changes nothing, to the bit (§9).
  for (k in 1:3) {
    p <- sample(n)
    expect_identical(act_lift(fit, d[p, ], g = 5L), L)
    expect_identical(act_gini(fit, d[p, ]), act_gini(fit, d))
  }
  # Every rate lies in one group: three rates, three groups, two empty.
  rate <- predict(fit, d, type = "response")
  grp <- direct_lift_groups(rate, 5L)
  expect_true(all(tapply(grp, rate, function(x) length(unique(x))) == 1L))
  expect_identical(L$lift$n, as.integer(tabulate(grp, nbins = 5L)))
  expect_identical(sum(L$lift$n == 0L), 2L)
  empty <- L$lift$n == 0L
  expect_identical(L$lift$exposure[empty], c(0, 0))
  expect_identical(L$lift$observed[empty], c(0, 0))
  expect_identical(L$lift$predicted[empty], c(0, 0))
  expect_true(all(is.na(L$lift$lift[empty])))
  expect_true(all(is.na(L$double_lift[empty, ])))
  ref <- direct_lift(rate, d$y, d$e, rate * d$e, 5L)
  for (col in c("n", "exposure", "observed", "predicted"))
    expect_equal(L$lift[[col]], ref[[col]], tolerance = 1e-12, label = col)
  expect_equal(L$lift$lift[!empty], ref$lift[!empty], tolerance = 1e-12)
  # Untied rates keep the rule ceiling(i g / n), so each group has n / g rows.
  withr::local_seed(81)
  u <- data.frame(x = rnorm(500L))
  u$y <- rpois(500L, exp(-1 + 0.3 * u$x))
  fit_u <- act_fit(y ~ t_linear(x), poisson(), data = u)
  expect_identical(act_lift(fit_u, u, g = 4L)$lift$n, rep(125L, 4L))
})

test_that("the double lift is linear in the rows: one group per row stays fast (#110)", {
  skip_on_cran()
  withr::local_seed(110)
  make <- function(n) {
    d <- data.frame(a = factor(sample(letters[1:5], n, TRUE)), x = rnorm(n),
                    exposure = runif(n, 0.2, 1))
    d$y <- rpois(n, 0.3 * d$exposure * exp(0.2 * as.integer(d$a) + 0.3 * d$x))
    d
  }
  # The cost at g = n grows with the rows as a ratio of times, not against
  # a wall clock, so a slow machine or valgrind's 20 to 50 times changes
  # nothing (#133). A cell loop over g groups and the levels costs
  # O(g x levels x n), 16 times as much at 4n; one tabulation, sorting
  # included, about 4 times, less with the fixed costs. Each time is per
  # call over as many calls as take a quarter of a second, so that a clock
  # that ticks every 16 ms, as Windows' does, cannot round it to zero, the
  # less of two such runs, after a first call that warms up.
  timed <- function(d) {
    fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                   offset = log(exposure), data = d)
    L <- act_lift(fit, d, g = nrow(d))
    per_call <- function() {
      start <- proc.time()[["elapsed"]]
      calls <- 0L
      repeat {
        act_lift(fit, d, g = nrow(d))
        calls <- calls + 1L
        t <- proc.time()[["elapsed"]] - start
        if (t >= 0.25) return(t / calls)
      }
    }
    list(t = min(per_call(), per_call()), fit = fit, L = L)
  }
  small <- timed(make(1500L))
  d <- make(6000L)
  big <- timed(d)
  expect_lt(big$t / small$t, 8)
  n <- nrow(d); fit <- big$fit; L <- big$L
  # Oracle: each cell's rate written out from the groups.
  rate <- predict(fit, d, type = "response")
  grp <- direct_lift_groups(rate, n)
  overall <- sum(d$y) / sum(d$exposure)
  want <- matrix(NA_real_, n, 5L, dimnames = list(NULL, letters[1:5]))
  cell <- split(seq_len(n), list(grp, d$a), drop = TRUE)
  for (nm in names(cell)) {
    idx <- cell[[nm]]
    ex <- sum(d$exposure[idx])
    if (ex > 0) want[grp[idx[1]], as.character(d$a[idx[1]])] <- (sum(d$y[idx]) / ex) / overall
  }
  expect_equal(L$double_lift, want, tolerance = 1e-12)
})
