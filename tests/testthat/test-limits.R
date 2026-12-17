test_that("max_coef is straddled: max_coef - 1 and max_coef fit, max_coef + 1 refuses", {
  # A factor with L levels contributes L - 1 columns plus the intercept.
  mk <- function(levels) {
    data.frame(f = factor(rep(seq_len(levels), length.out = 4L * levels)),
               y = seq_len(4L * levels))
  }
  k <- function(levels) levels # intercept + (levels - 1)
  d <- mk(10L) # k = 10
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 10))
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 11))
  expect_error(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 9),
               class = "zuactglm_error_size")
})

test_that("max_coef counts the coefficients left after empty levels are removed (#36)", {
  # Ten declared levels, two without rows: the intercept and seven levels.
  d <- data.frame(f = factor(rep(letters[1:8], length.out = 80L), levels = letters[1:10]),
                  y = seq_len(80L))
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 8))
  expect_silent(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 9))
  expect_error(act_fit(y ~ t_nominal(f), family = gaussian(), data = d, max_coef = 7),
               class = "zuactglm_error_size")
})

test_that("act_lift()'s g is straddled at 2 and at nrow(data) (Stage 9)", {
  d <- pricing_fixture(n = 60L)
  withr::local_seed(9)
  d$x <- rnorm(nrow(d)) # untied rates: the groups are as equal as n / g allows
  fit <- act_fit(y ~ t_linear(x), family = poisson(), offset = log(exposure),
                 data = d, lambda = 0)
  tied <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  data = d, lambda = 0)
  n <- nrow(d)
  expect_error(act_lift(fit, d, g = 1L), class = "zuactglm_error_data")
  expect_error(act_lift(fit, d, g = n + 1L), class = "zuactglm_error_data")
  # Each accepted g cuts the rows into g groups of floor or ceiling n / g,
  # and the groups' observed counts add up to the data's. With tied rates
  # (a factor-only fit) the g groups keep each tie block whole (#81).
  for (g in c(2L, 3L, n - 1L, n)) {
    L <- act_lift(fit, d, g = g)$lift
    expect_identical(nrow(L), g)
    expect_true(all(L$n %in% c(n %/% g, -(-n %/% g))))
    expect_identical(sum(L$n), n)
    expect_equal(sum(L$observed), sum(d$y))
    Lt <- act_lift(tied, d, g = g)$lift
    expect_identical(nrow(Lt), g)
    rate <- predict(tied, d, type = "response")
    expect_identical(Lt$n, as.integer(tabulate(direct_lift_groups(rate, g), nbins = g)))
    expect_equal(sum(Lt$observed), sum(d$y))
  }
})

test_that("act_folds()'s k is straddled at 2 (Stage 9)", {
  g <- sprintf("pol%03d", 1:40)
  expect_error(act_folds(g, k = 1L), class = "zuactglm_error_data")
  for (k in 2:3) {
    f <- act_folds(g, k = k)
    expect_true(all(f %in% seq_len(k)))
    expect_identical(sort(unique(f)), seq_len(k))
  }
})

test_that("t_spline()'s df is straddled at 4 (Stage 9)", {
  d <- data.frame(x = seq(0, 1, length.out = 80))
  d$y <- 1 + sin(4 * d$x)
  expect_error(t_spline(x, df = 3), class = "zuactglm_error_data")
  k <- vapply(4:5, function(df) {
    fit <- act_fit(y ~ t_spline(x, df = df, penalty = "none"), family = gaussian(), data = d)
    length(fit$coefficients)
  }, integer(1))
  # One coefficient per basis column the intercept leaves.
  expect_identical(diff(k), 1L)
})

test_that("max_coef alone refuses, at any thread count (#49)", {
  d <- data.frame(f = factor(rep(1:10, length.out = 40L)), y = 1:40)
  for (th in c(1L, 3L)) {
    run <- function(m) act_fit(y ~ t_nominal(f), family = gaussian(), data = d,
                               max_coef = m, threads = th)
    expect_silent(run(11))
    expect_silent(run(10))
    expect_error(run(9), class = "zuactglm_error_size")
  }
})

test_that("act_fit()'s integer controls are whole numbers, straddled at their limits (#82)", {
  withr::local_seed(82)
  n <- 300L
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = sample(sprintf("p%02d", 1:60), n, TRUE))
  d$y <- 1 + 0.5 * d$x + rnorm(n)
  fit_with <- function(...) act_fit(y ~ t_linear(x, penalty = "lasso") + t_linear(z),
                                    gaussian(), data = d, ...)
  big <- .Machine$integer.max + 1
  refused <- list("a", "5", NA, NA_real_, NA_integer_, NaN, -1, 0.5, 2.5, Inf, -Inf, big,
                  c(5, 6), numeric(0), TRUE, list(5))
  for (arg in c("maxit", "inner_maxit", "max_coef", "nlambda", "k")) {
    for (v in refused)
      expect_error(do.call(fit_with, stats::setNames(list(v), arg)),
                   class = "zuactglm_error_data", label = paste(arg, deparse(v)))
  }
  # Below each lower limit refused; at it, and an integer-valued double,
  # accepted: inner_maxit = 5000 (a double) used to fail in the solver.
  expect_error(fit_with(maxit = 0), class = "zuactglm_error_data")
  # One IRLS step never shows convergence: accepted, then not converged.
  expect_error(fit_with(maxit = 1), class = "zuactglm_error_converge")
  ref <- fit_with(lambda = 1)
  expect_identical(fit_with(lambda = 1, maxit = 50L)$coefficients, ref$coefficients)
  expect_identical(fit_with(lambda = 1, maxit = .Machine$integer.max)$coefficients,
                   ref$coefficients)
  expect_identical(fit_with(lambda = 1, inner_maxit = 5000)$coefficients, ref$coefficients)
  expect_identical(fit_with(lambda = 1, inner_maxit = .Machine$integer.max)$control$inner_maxit,
                   .Machine$integer.max)
  expect_error(fit_with(lambda = 1, inner_maxit = 0), class = "zuactglm_error_data")
  expect_error(fit_with(lambda = 1, inner_maxit = 1), class = "zuactglm_error_converge")
  expect_error(fit_with(max_coef = 0), class = "zuactglm_error_data")
  expect_error(fit_with(max_coef = 2), class = "zuactglm_error_size")
  expect_identical(fit_with(max_coef = 3)$coefficients, fit_with()$coefficients)
  expect_identical(fit_with(max_coef = .Machine$integer.max)$coefficients, fit_with()$coefficients)
  expect_error(fit_with(lambda = "path", nlambda = 0), class = "zuactglm_error_data")
  one <- fit_with(lambda = "path", nlambda = 1)
  expect_identical(act_path(one)$lambda, act_path(fit_with(lambda = "path", nlambda = 5))$lambda[1])
  expect_identical(ncol(act_path(one)$coefficients), 1L)
  expect_identical(length(act_path(fit_with(lambda = "path", nlambda = 2.0))$lambda), 2L)
  expect_error(fit_with(lambda = "cv", group = g, k = 1), class = "zuactglm_error_data")
  expect_identical(ncol(fit_with(lambda = "cv", group = g, k = 2, nlambda = 3)$cv$fold), 2L)
  # k = integer.max is a whole number, refused only because its folds are
  # empty (D39).
  expect_error(fit_with(lambda = "cv", group = g, k = .Machine$integer.max, nlambda = 3),
               class = "zuactglm_error_data")
  expect_snapshot(fit_with(lambda = "cv", group = g, k = .Machine$integer.max, nlambda = 3),
                  error = TRUE)
  expect_error(act_folds(d$g, k = big), class = "zuactglm_error_data")
})

test_that("tolerances, lambda and lambda.min.ratio are straddled at their limits (#82)", {
  withr::local_seed(83)
  n <- 300L
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.5 * d$x + rnorm(n)
  fit_with <- function(...) act_fit(y ~ t_linear(x, penalty = "lasso") + t_linear(z),
                                    gaussian(), data = d, ...)
  not_data <- function(expr) {
    e <- tryCatch({ expr; NULL }, error = identity)
    expect_false(inherits(e, "zuactglm_error_data"),
                 label = if (is.null(e)) "no error" else conditionMessage(e))
  }
  refused <- list("a", NA, NA_real_, NaN, Inf, -Inf, c(1e-8, 1e-8), numeric(0), TRUE)
  for (arg in c("tol", "inner_tol", "lambda.min.ratio"))
    for (v in c(refused, list(0, -1e-300)))
      expect_error(do.call(fit_with, stats::setNames(list(lambda = "path", nlambda = 3, v),
                                                      c("lambda", "nlambda", arg))),
                   class = "zuactglm_error_data", label = paste(arg, deparse(v)))
  # Tolerances in (0, Inf): the smallest positive double accepted.
  not_data(fit_with(lambda = 1, tol = 4.9e-324))
  not_data(fit_with(lambda = 1, inner_tol = 4.9e-324))
  # The largest stops at the first step.
  expect_identical(fit_with(lambda = 1, tol = 1.7e308, maxit = 2)$n_iter, 1L)
  # lambda.min.ratio in (0, 1): 1 refused, just below it a path down to it.
  expect_error(fit_with(lambda = "path", nlambda = 3, lambda.min.ratio = 1),
               class = "zuactglm_error_data")
  near <- fit_with(lambda = "path", nlambda = 3, lambda.min.ratio = 1 - 2^-52)
  expect_equal(act_path(near)$lambda[3] / act_path(near)$lambda[1], 1 - 2^-52)
  tiny <- fit_with(lambda = "path", nlambda = 3, lambda.min.ratio = 1e-300)
  expect_equal(act_path(tiny)$lambda[3] / act_path(tiny)$lambda[1], 1e-300)
  # lambda >= 0: below 0 refused, 0 the unpenalised fit; one value or
  # "path" or "cv", not several.
  for (v in c(refused, list(-1e-300, c("path", "cv"), "foo", c(0, 1))))
    expect_error(fit_with(lambda = v), class = "zuactglm_error_data", label = deparse(v))
  expect_identical(fit_with(lambda = 0)$coefficients, fit_with()$coefficients)
  expect_equal(fit_with(lambda = 1e-300)$coefficients, fit_with()$coefficients,
               tolerance = 1e-10)
  # rule is one of its values; start is finite.
  expect_error(fit_with(lambda = "path", rule = "max"), class = "zuactglm_error_data")
  expect_error(fit_with(lambda = "path", rule = c("1se", "min")), class = "zuactglm_error_data")
  for (v in list(c(1, NA, 0), c(1, Inf, 0), c("1", "0", "0")))
    expect_error(fit_with(start = v), class = "zuactglm_error_data", label = deparse(v))
  # batch_size, set by an option, is a whole number at least 1.
  for (v in list(0, -1, 1.5, "a", NA, .Machine$integer.max + 1))
    expect_error(withr::with_options(list(zuactglm.batch_size = v), fit_with()),
                 class = "zuactglm_error_data", label = deparse(v))
  for (v in list(1, 1L, .Machine$integer.max))
    expect_identical(withr::with_options(list(zuactglm.batch_size = v), fit_with())$coefficients,
                     fit_with()$coefficients)
  # The formula is two-sided.
  expect_error(act_fit(~ t_linear(x), data = d), class = "zuactglm_error_data")
  expect_error(act_fit("y ~ t_linear(x)", data = d), class = "zuactglm_error_data")
  # The Tweedie power interval (1, 2), open at both ends.
  for (p in list(1, 2, 0.5, NA, "1.5", c(1.2, 1.5)))
    expect_error(act_tweedie(p), class = "zuactglm_error_data", label = deparse(p))
  expect_identical(act_tweedie(1 + 2^-52)$power, 1 + 2^-52)
  expect_identical(act_tweedie(2 - 2^-52)$power, 2 - 2^-52)
})

test_that("prior weights are finite and non-negative; zero drops a row (#82)", {
  withr::local_seed(84)
  n <- 200L
  d <- data.frame(x = rnorm(n), w = runif(n, 0.5, 2))
  d$y <- rpois(n, exp(0.2 + 0.3 * d$x))
  run <- function(w1) {
    d$w[1] <- w1
    act_fit(y ~ t_linear(x), poisson(), data = d, weights = w)
  }
  # A negative or infinite weight is refused, as glm() refuses it; they used
  # to be dropped and counted.
  for (v in c(-1e-300, -1, Inf, -Inf, NaN))
    expect_error(run(v), class = "zuactglm_error_data", label = format(v))
  expect_error(glm(y ~ x, poisson(), data = transform(d, w = replace(w, 1, -1e-300)),
                   weights = w), "negative weights")
  # Zero drops the row and counts it; the smallest positive weight keeps it.
  at0 <- run(0)
  expect_identical(at0$dropped, 1L)
  expect_equal(unname(coef(at0)),
               unname(coef(glm_tight(y ~ x, poisson(), data = d[-1, ], weights = w))),
               tolerance = 1e-8)
  tiny <- run(1e-300)
  expect_identical(tiny$dropped, 0L)
  expect_identical(tiny$nobs, n)
  # The refit reads the weights again and refuses them the same way.
  fit <- act_fit(y ~ t_linear(x, penalty = "lasso"), poisson(), data = d, weights = w,
                 lambda = 0.1)
  bad <- transform(d, w = replace(w, 2, -1))
  expect_error(act_refit(fit, data = bad), class = "zuactglm_error_data")
})

test_that("term arguments are refused with zuactglm_error_data (#82)", {
  withr::local_seed(85)
  n <- 200L
  d <- data.frame(x = rnorm(n), f = factor(sample(letters[1:3], n, TRUE)),
                  o = factor(sample(1:4, n, TRUE), ordered = TRUE))
  d$y <- rpois(n, exp(0.2 + 0.3 * d$x))
  bad_weight <- list(-1e-300, -1, Inf, NA, NaN, "1", c(1, 2), numeric(0), TRUE)
  for (w in bad_weight) {
    lab <- deparse(w)
    expect_error(t_linear(x, penalty = "lasso", weight = w),
                 class = "zuactglm_error_data", label = lab)
    expect_error(t_nominal(f, penalty = "lasso", weight = w),
                 class = "zuactglm_error_data", label = lab)
    expect_error(t_inter(f, o, penalty = "lasso", weight = w),
                 class = "zuactglm_error_data", label = lab)
    expect_error(t_fused(o, weight = w), class = "zuactglm_error_data", label = lab)
    expect_error(t_spline(x, weight = w), class = "zuactglm_error_data", label = lab)
  }
  # weight >= 0: 0 leaves the term unpenalised (#77), the smallest positive
  # weight penalises it.
  expect_identical(t_linear(x, penalty = "lasso", weight = 0)$weight, 0)
  expect_identical(t_linear(x, penalty = "lasso", weight = 4.9e-324)$weight, 4.9e-324)
  for (v in list("foo", c("none", "lasso"), NA, 1, ""))
    for (ctor in list(function(v) t_linear(x, penalty = v), function(v) t_nominal(f, penalty = v),
                      function(v) t_inter(f, o, penalty = v), function(v) t_fused(o, penalty = v),
                      function(v) t_spline(x, penalty = v), function(v) t_linear(x, na = v),
                      function(v) t_linear(x, bound = v), function(v) t_fused(o, monotone = v),
                      function(v) t_spline(x, monotone = v), function(v) t_spline(x, na = v)))
      expect_error(ctor(v), class = "zuactglm_error_data", label = deparse(v))
  # match.arg()'s partial matching is kept.
  expect_identical(t_fused(o, monotone = "inc")$monotone, "increasing")
  for (b in list(c("a", "b"), NA, NA_character_, character(0), TRUE, list("a")))
    for (ctor in list(function(b) t_nominal(f, base = b), function(b) t_fused(o, base = b)))
      expect_error(ctor(b), class = "zuactglm_error_data", label = deparse(b))
  # The terms may be written with the package's name.
  fit <- act_fit(y ~ zuactglm::t_linear(x) + zuactglm::t_nominal(f), poisson(), data = d)
  expect_identical(fit$coefficients, act_fit(y ~ t_linear(x) + t_nominal(f), poisson(),
                                             data = d)$coefficients)
  expect_error(act_fit(y ~ stats::t_linear(x), poisson(), data = d), class = "zuactglm_error_data")
  # predict()'s type.
  expect_error(predict(fit, d, type = "foo"), class = "zuactglm_error_data")
})

test_that("max_coef is checked before any spline basis is built (#114)", {
  withr::local_seed(114)
  d <- data.frame(x = runif(400), f = factor(sample(letters[1:3], 400, TRUE)))
  d$y <- rpois(400, 1)
  count <- new.env()
  count$n <- 0L
  trace("splineDesign", tracer = bquote(assign("n", get("n", .(count)) + 1L, envir = .(count))), print = FALSE,
        where = asNamespace("splines"))
  on.exit(untrace("splineDesign", where = asNamespace("splines")), add = TRUE)
  # 1 + 2 + 199 coefficients; the basis would be 400 x 200 doubles.
  err <- expect_error(act_fit(y ~ t_nominal(f) + t_spline(x, df = 200), poisson(), data = d,
                              max_coef = 50),
                      class = "zuactglm_error_size")
  expect_match(conditionMessage(err), "202 coefficients exceed max_coef = 50", fixed = TRUE)
  expect_identical(count$n, 0L)
  # Within the limit the basis is built, once per spline term.
  fit <- act_fit(y ~ t_nominal(f) + t_spline(x, df = 6), poisson(), data = d, lambda = 1,
                 max_coef = 8)
  expect_length(fit$coefficients, 8L)
  expect_gt(count$n, 0L)
})

test_that("the max_coef refusal names the largest terms by coefficient count (§4.5, #131)", {
  withr::local_seed(131)
  n <- 400L
  d <- data.frame(x = runif(n), z = runif(n), w = runif(n),
                  f = factor(sample(letters[1:3], n, TRUE)),
                  g = factor(sample(LETTERS[1:4], n, TRUE)))
  d$y <- rpois(n, 1)
  # 1 + 2 + 19 + 7 + 6 + 1 = 36 coefficients: the spline of x has 19, the
  # spline of z 7, the interaction of f and g its 6 cells.
  err <- expect_error(
    act_fit(y ~ t_nominal(f) + t_spline(x, df = 20) + t_spline(z, df = 8) + t_inter(f, g) +
              t_linear(w), poisson(), data = d, max_coef = 30),
    class = "zuactglm_error_size")
  expect_identical(err$coefficients, 36L)
  expect_identical(err$max_coef, 30L)
  expect_identical(err$terms, c(`t_spline(x)` = 19L, `t_spline(z)` = 7L, `t_inter(f, g)` = 6L,
                                `t_nominal(f)` = 2L, `t_linear(w)` = 1L))
  expect_snapshot(act_fit(y ~ t_nominal(f) + t_spline(x, df = 20) + t_spline(z, df = 8) +
                            t_inter(f, g) + t_linear(w), poisson(), data = d, max_coef = 30),
                  error = TRUE)
  # One term: the message names it alone.
  err <- expect_error(act_fit(y ~ t_spline(x, df = 20), poisson(), data = d, max_coef = 5),
                      class = "zuactglm_error_size")
  expect_identical(err$terms, c(`t_spline(x)` = 19L))
})
