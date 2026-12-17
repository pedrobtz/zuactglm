# Stage 5: act_refit() — unshrunk refit on the selected structure, with
# standard errors, equal to glm() on the collapsed design (D5).

test_that("refit coefficients and SEs equal glm() on the collapsed design", {
  withr::local_seed(11)
  n <- 400
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  d <- data.frame(y = rpois(n, 1.5), f = f, x = rnorm(n), exposure = runif(n, 0.5, 1))
  fit <- act_fit(y ~ t_fused(f) + t_linear(x), family = poisson(),
                 offset = log(exposure), data = d, lambda = 10) # partial merge
  g <- act_groups(fit)[[1]]
  expect_gt(length(unique(g$group)), 1L)
  expect_lt(length(unique(g$group)), nlevels(d$f))
  r <- act_refit(fit)
  coll <- factor(g$group[match(as.character(d$f), g$level)], levels = sort(unique(g$group)))
  d2 <- d; d2$f <- coll
  gm <- if (nlevels(coll) > 1L)
    glm_tight(y ~ f + x, family = poisson(), offset = log(exposure), data = d2)
  else glm_tight(y ~ x, family = poisson(), offset = log(exposure), data = d2)
  expect_equal(unname(r$coefficients), unname(coef(gm)), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(summary(gm)$coefficients[, 2]), tolerance = 1e-8)
})

test_that("refit keeps surviving terms and drops zero ones", {
  withr::local_seed(2027)
  n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1)) # x2 has no effect
  fit <- act_fit(y ~ t_linear(x1, penalty = "lasso") + t_linear(x2, penalty = "lasso"),
                 family = poisson(), offset = log(exposure), data = d, lambda = 30)
  expect_true(abs(fit$coefficients["x2"]) <= 1e-10)
  expect_true(abs(fit$coefficients["x1"]) > 1e-6)
  r <- act_refit(fit)
  expect_false("x2" %in% names(r$coefficients))
  expect_true("x1" %in% names(r$coefficients))
  gm <- glm_tight(y ~ x1, family = poisson(), offset = log(exposure), data = d)
  expect_equal(unname(r$coefficients), unname(coef(gm)), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(summary(gm)$coefficients[, 2]), tolerance = 1e-5)
})

test_that("refit standard errors use the kept rows' offset when rows are dropped (#31)", {
  withr::local_seed(31)
  n <- 300L
  d <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE)),
                  off = rnorm(n, 0, 0.3), w = runif(n, 0.5, 2))
  d$y <- 2 + d$off + 0.5 * (d$a == "q") + rnorm(n)
  d$w[1:7] <- 0 # dropped rows: the dispersion is over the other 293
  fit <- act_fit(y ~ t_nominal(a), family = gaussian(), offset = off, weights = w,
                 data = d, lambda = 0)
  r <- expect_no_warning(act_refit(fit))
  kept <- d[-(1:7), ]
  kept$a <- relevel(kept$a, fit$structure[[1]]$base) # the fit's base level
  gm <- glm_tight(y ~ a, family = gaussian(), offset = off, weights = w, data = kept)
  expect_equal(unname(r$se), unname(summary(gm)$coefficients[, 2]), tolerance = 1e-8)
})

test_that("the refit of a streamed fit is bit-identical to the in-memory refit (#30)", {
  cases <- list(
    list(d = pricing_fixture(), form = pricing_form, lambda = 0.05),
    list(d = fused_pricing_fixture(), form = fused_pricing_form, lambda = 60),
    list(d = nominal_drop_fixture(), form = y ~ t_nominal(a, penalty = "lasso"),
         lambda = 20)
  )
  for (cs in cases) {
    d <- cs$d
    src <- stream_of(d)
    f_mem <- act_fit(cs$form, family = poisson(), offset = log(exposure),
                     weights = exposure, data = d, lambda = cs$lambda)
    f_str <- act_fit(cs$form, family = poisson(), offset = log(exposure),
                     weights = exposure, data = src, lambda = cs$lambda)
    expect_identical(coef(f_str), coef(f_mem))
    r_mem <- act_refit(f_mem)
    r_str <- act_refit(f_str)
    expect_identical(r_str$coefficients, r_mem$coefficients)
    expect_identical(r_str$se, r_mem$se)
    expect_identical(r_str$vcov, r_mem$vcov)
  }
})

test_that("act_relativities() and act_tariff() on a streamed fit match in-memory (#30)", {
  d <- fused_pricing_fixture()
  withr::local_seed(30)
  d$b <- factor(sample(c("u", "v", "w"), nrow(d), TRUE))
  form <- y ~ t_fused(f) + t_nominal(b, penalty = "lasso")
  src <- stream_of(d)
  f_mem <- act_fit(form, family = poisson(), offset = log(exposure), data = d, lambda = 60)
  f_str <- act_fit(form, family = poisson(), offset = log(exposure), data = src, lambda = 60)
  for (v in c("f", "b"))
    expect_identical(act_relativities(f_str, v), act_relativities(f_mem, v))
  dir_mem <- file.path(withr::local_tempdir(), "tariff_mem")
  dir_str <- file.path(withr::local_tempdir(), "tariff_str")
  act_tariff(f_mem, dir_mem)
  act_tariff(f_str, dir_str)
  files <- sort(list.files(dir_mem))
  expect_identical(sort(list.files(dir_str)), files)
  for (fl in files) {
    a <- file.path(dir_mem, fl)
    b <- file.path(dir_str, fl)
    expect_identical(readBin(b, "raw", file.size(b)), readBin(a, "raw", file.size(a)))
  }
})

test_that("a batch source the refit cannot read again is a data error (#30)", {
  d <- pricing_fixture()
  batches <- split(d, rep(1:4, each = 100))
  used <- FALSE
  once <- function() {
    if (used) stop("the stream is consumed")
    used <<- TRUE
    batches
  }
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = once, lambda = 0.05)
  expect_error(act_refit(fit), class = "zuactglm_error_data")
  expect_error(act_tariff(fit, file.path(withr::local_tempdir(), "tariff")),
               class = "zuactglm_error_data")
  # A source that yields other rows the second time is not the fit's data.
  calls <- 0L
  shrinking <- function() {
    calls <<- calls + 1L
    if (calls == 1L) batches else batches[1:3]
  }
  fit2 <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  data = shrinking, lambda = 0.05)
  expect_error(act_refit(fit2), class = "zuactglm_error_data")
  # A source that yields no batches at all is refused too.
  calls <- 0L
  empty <- function() {
    calls <<- calls + 1L
    if (calls == 1L) batches else list()
  }
  fit3 <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                  data = empty, lambda = 0.05)
  expect_error(act_refit(fit3), class = "zuactglm_error_data")
})

test_that("predict() on the refit's fit scores raw fused levels (#30)", {
  withr::local_seed(11)
  n <- 400
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  d <- data.frame(y = rpois(n, 1.5), f = f, x = rnorm(n), exposure = runif(n, 0.5, 1))
  fit <- act_fit(y ~ t_fused(f) + t_linear(x), family = poisson(),
                 offset = log(exposure), data = d, lambda = 10) # partial merge
  g <- act_groups(fit)[[1]]
  expect_gt(length(unique(g$group)), 1L)
  expect_lt(length(unique(g$group)), nlevels(d$f))
  r <- act_refit(fit)
  d2 <- d
  d2$f <- factor(g$group[match(as.character(d$f), g$level)])
  gm <- glm_tight(y ~ f + x, family = poisson(), offset = log(exposure), data = d2)
  expect_equal(unname(predict(r$fit, d)), unname(gm$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  # new rows with the raw levels score through the same map
  new <- d[c(5, 1, 9), ]
  expect_equal(unname(predict(r$fit, new, type = "response")),
               unname(predict(gm, d2[c(5, 1, 9), ], type = "response")) / new$exposure,
               tolerance = 1e-8)
  bad <- d[1:2, ]
  bad$f <- factor(c("a", "z"))
  expect_error(predict(r$fit, bad), class = "zuactglm_error_data")
})

test_that("predict() on the refit's fit scores a nominal level merged with the base (#30)", {
  d <- nominal_drop_fixture()
  fit <- act_fit(y ~ t_nominal(a, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 20)
  expect_equal(unname(fit$coefficients[["a d"]]), 0)
  r <- act_refit(fit)
  d2 <- d
  d2$a[d2$a == "d"] <- "a"
  d2$a <- droplevels(d2$a)
  gm <- glm_tight(y ~ a, family = poisson(), offset = log(exposure), data = d2)
  expect_equal(unname(predict(r$fit, d)), unname(gm$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  bad <- d[1:2, ]
  bad$a <- factor(c("a", "z"))
  expect_error(predict(r$fit, bad), class = "zuactglm_error_data")
})

test_that("a dropped term does not shift the refit's later terms (#38)", {
  withr::local_seed(38)
  n <- 2000L
  d <- data.frame(
    f = factor(sample(letters[1:4], n, TRUE), levels = letters[1:4], ordered = TRUE),
    b = factor(sample(c("p", "q", "r"), n, TRUE, prob = c(0.5, 0.3, 0.2))),
    c = factor(sample(c("u", "v"), n, TRUE)),
    exposure = runif(n, 0.5, 1)
  )
  # f has no effect, so it fuses away; b's level q equals the base p.
  d$y <- rpois(n, d$exposure * exp(-1 + 0.6 * (d$b == "r") + 0.4 * (d$c == "v")))
  fit <- act_fit(y ~ t_fused(f) + t_nominal(b, penalty = "lasso") + t_nominal(c),
                 family = poisson(), offset = log(exposure), data = d, lambda = 30)
  expect_length(unique(act_groups(fit)[[1]]$group), 1L) # f fully fused
  expect_equal(unname(fit$coefficients[["b q"]]), 0)    # q merged with the base
  expect_true(abs(fit$coefficients[["b r"]]) > 0)
  rf <- act_refit(fit)
  # Oracle: glm() on the selected structure, f dropped, q merged with p.
  d$b2 <- factor(ifelse(d$b == "q", "p", as.character(d$b)))
  ref <- glm_tight(y ~ b2 + c, family = poisson(), offset = log(exposure), data = d)
  expect_equal(rf$fit$deviance, ref$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(rf$fit, d)), unname(ref$linear.predictors - log(d$exposure)),
               tolerance = 1e-8)
  expect_identical(vapply(rf$fit$terms, function(tm) deparse(tm$f), ""), c("b", "c"))
})

test_that("act_refit() of a penalised cbind() fit equals glm() on the collapsed design (#59)", {
  withr::local_seed(59)
  n <- 600L
  x <- rnorm(n)
  a <- factor(sample(letters[1:4], n, TRUE))
  m <- rpois(n, 5) + 1
  s <- rbinom(n, m, plogis(-0.5 + 0.7 * x + 0.5 * (a == "c")))
  d <- data.frame(s, fl = m - s, x, a, pw = runif(n, 0.5, 2))
  fit <- act_fit(cbind(s, fl) ~ t_linear(x) + t_nominal(a, penalty = "lasso"),
                 family = binomial(), data = d, weights = pw, lambda = 20)
  st <- fit$structure[[2]]
  lv <- setdiff(st$levels, st$base)
  zero <- lv[abs(fit$coefficients[paste("a", lv)]) <= 1e-8]
  expect_length(zero, 1L) # one level merged with the base, two kept
  r <- act_refit(fit)
  # Oracle: glm() with the zero level merged with the base.
  d$a2 <- relevel(factor(ifelse(d$a %in% zero, st$base, as.character(d$a))), st$base)
  g <- glm_tight(cbind(s, fl) ~ x + a2, family = binomial(), data = d, weights = pw)
  expect_equal(unname(r$coefficients), unname(coef(g)), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(summary(g)$coefficients[, 2]), tolerance = 1e-8)
  expect_equal(r$fit$deviance, g$deviance, tolerance = 1e-8)
  # The refit merged the zero level with the base and kept the others. A
  # logit fit has no relativities, which need a log link (#104).
  expect_false(paste("a", zero) %in% names(r$coefficients))
  expect_true(all(paste("a", setdiff(lv, zero)) %in% names(r$coefficients)))
  expect_error(act_relativities(fit, "a"), class = "zuactglm_error_data")
})

test_that("act_refit() takes Pearson's dispersion for every family that has one (#61)", {
  withr::local_seed(8)
  n <- 2000L
  d <- data.frame(f = factor(sample(letters[1:3], n, TRUE)), x = rnorm(n),
                  w = runif(n, 0.5, 2))
  mu <- exp(0.5 + 0.3 * (d$f == "b") + 0.2 * d$x)
  d$cnt <- rnbinom(n, mu = mu, size = 1.5) # overdispersed counts
  d$amt <- rgamma(n, shape = 2, scale = mu / 2)
  d$tw <- rtweedie_cpg(mu, 1.5, 1.5)
  m <- rpois(n, 6) + 1
  d$s <- rbinom(n, m, rbeta(n, 2, 3)) # overdispersed successes
  d$fl <- m - d$s
  d$w0 <- d$w
  d$w0[1:9] <- 0 # dropped rows: the dispersion is over the others
  cases <- list(
    list("quasipoisson", cnt ~ t_nominal(f, penalty = "lasso") + t_linear(x), quasipoisson(), NULL),
    list("quasibinomial", cbind(s, fl) ~ t_nominal(f, penalty = "lasso") + t_linear(x),
         quasibinomial(), "w"),
    list("inverse.gaussian(log)", amt ~ t_nominal(f, penalty = "lasso") + t_linear(x),
         inverse.gaussian(link = "log"), NULL),
    list("Gamma(log), dropped rows", amt ~ t_nominal(f, penalty = "lasso") + t_linear(x),
         Gamma(link = "log"), "w0"),
    list("quasi(log, mu)", cnt ~ t_nominal(f, penalty = "lasso") + t_linear(x),
         quasi(link = "log", variance = "mu"), "w"),
    list("Tweedie", tw ~ t_nominal(f, penalty = "lasso") + t_linear(x), act_tweedie(1.5), "w")
  )
  for (cs in cases) {
    d$pw <- if (is.null(cs[[4]])) rep(1, n) else d[[cs[[4]]]]
    # The default tol: a non-canonical link (inverse.gaussian with log)
    # stopped about 5e-8 from the optimum before its step test (D47, #123),
    # and needed tol = 1e-14 here. The refit runs under the fit's own limits.
    fit <- act_fit(cs[[2]], family = cs[[3]], data = d, weights = pw, lambda = 1e-4)
    r <- act_refit(fit)
    expect_length(r$coefficients, 4L) # nothing merged at this λ
    # Oracle: glm() on the kept rows with the fit's base level; for the
    # Tweedie, glm()'s IRLS with act_tweedie()'s family functions.
    kept <- d[d$pw > 0, ]
    kept$f <- relevel(kept$f, fit$structure[[1]]$base)
    g <- glm_tight(update(cs[[2]], . ~ f + x), family = cs[[3]], data = kept, weights = pw)
    expect_equal(unname(r$coefficients), unname(coef(g)), tolerance = 1e-8, label = cs[[1]])
    expect_equal(unname(r$se), unname(summary(g)$coefficients[, 2]), tolerance = 1e-8,
                 label = cs[[1]])
    expect_equal(r$dispersion, summary(g)$dispersion, tolerance = 1e-8, label = cs[[1]])
    expect_false(any(r$at_bound))
    if (cs[[1]] == "Tweedie") {
      # The Tweedie's standard errors written out: Pearson's dispersion over
      # n - k, times the inverse of X'WX with W = w mu^(2 - p) (log link).
      mu_g <- fitted(g)
      X <- model.matrix(~ f + x, kept)
      phi <- sum(kept$pw * (kept$tw - mu_g)^2 / mu_g^1.5) / (nrow(kept) - ncol(X))
      se <- sqrt(phi * diag(solve(crossprod(X, kept$pw * mu_g^0.5 * X))))
      expect_equal(unname(r$se), unname(se), tolerance = 1e-8)
      expect_equal(r$dispersion, phi, tolerance = 1e-8)
    }
  }
  # poisson() and binomial() keep the dispersion at 1.
  for (fam in list(poisson(), binomial())) {
    form <- if (fam$family == "poisson") cnt ~ t_linear(x) else cbind(s, fl) ~ t_linear(x)
    r <- act_refit(act_fit(form, family = fam, data = d))
    expect_identical(r$dispersion, 1)
  }
})

test_that("act_refit() gives a monotone spline's standard errors in the B-spline basis (#61)", {
  withr::local_seed(611)
  n <- 3000L
  d <- data.frame(x = runif(n, 0, 10))
  d$y <- rpois(n, exp(-1 + 0.3 * d$x)) # rising: the bound does not bind
  fit <- act_fit(y ~ t_spline(x, df = 6, monotone = "increasing", penalty = "ridge"),
                 family = poisson(), data = d, lambda = 0.01)
  r <- act_refit(fit)
  expect_false(any(r$at_bound))
  # Oracle: glm() on the refit's own basis, its first column dropped.
  B <- splines::splineDesign(r$fit$structure[[1]]$knots, d$x, 4L)[, -1L]
  # glm_tight(), settled to 1e-11: the refit's covariance is the Hessian at
  # its own coefficients, not at the last IRLS step's start, whose distance
  # from them (2e-8 here) depends on where the deviance test stops (#61).
  g <- glm_tight(y ~ B, family = poisson(), data = d)
  expect_equal(unname(r$coefficients), unname(coef(g)), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(summary(g)$coefficients[, 2]), tolerance = 1e-8)
  expect_equal(unname(r$vcov), unname(vcov(g)), tolerance = 1e-8)
  expect_identical(dimnames(r$vcov), list(names(r$coefficients), names(r$coefficients)))
})

test_that("act_refit() holds a binding monotone bound in its standard errors and flags it (#61)", {
  withr::local_seed(612)
  n <- 3000L
  d <- data.frame(x = runif(n, 0, 10))
  # Rises, then falls: "increasing" binds on the right.
  d$y <- rnbinom(n, mu = exp(-1 + 0.3 * pmin(d$x, 4) - 0.1 * pmax(d$x - 6, 0)), size = 3)
  fit <- act_fit(y ~ t_spline(x, df = 6, monotone = "increasing", penalty = "ridge"),
                 family = quasipoisson(), data = d, lambda = 0.01)
  r <- act_refit(fit)
  # The bound holds each step of the B-spline coefficients, from the dropped
  # first one at 0: a step at zero is the bound binding.
  step <- diff(c(0, r$coefficients[-1L]))
  tied <- c(FALSE, unname(abs(step) <= 1e-8))
  expect_true(any(tied))
  expect_identical(unname(r$at_bound), tied)
  expect_identical(names(r$at_bound), names(r$coefficients))
  # Oracle: the binding steps are part of the selected structure, so glm()
  # on the basis with each tied column merged into the one before it: the
  # columns of [1, B] M for the free steps, M the steps' map to coefficients.
  B <- splines::splineDesign(r$fit$structure[[1]]$knots, d$x, 4L)[, -1L]
  k <- ncol(B) + 1L
  M <- diag(k)
  M[-1L, -1L] <- lower.tri(diag(k - 1L), diag = TRUE)
  free <- !tied
  Z <- cbind(1, B) %*% M[, free]
  # glm_tight(), as above: a covariance one IRLS step behind the
  # coefficients was 4e-8 from it, and matched glm() at epsilon = 1e-14
  # only where both stopped alike, not on a build without long double.
  g <- glm_tight(d$y ~ 0 + Z, family = quasipoisson())
  V <- M[, free] %*% vcov(g) %*% t(M[, free])
  expect_equal(unname(r$coefficients), as.vector(M[, free] %*% coef(g)), tolerance = 1e-8)
  expect_equal(unname(r$vcov), V, tolerance = 1e-8)
  expect_equal(unname(r$se), sqrt(diag(V)), tolerance = 1e-8)
  expect_equal(r$dispersion, summary(g)$dispersion, tolerance = 1e-8)
})

test_that("act_refit() runs under the fit's max_coef, threads and batch size (#71)", {
  d <- pricing_fixture()
  fit <- withr::with_options(
    list(zuactglm.batch_size = 137L),
    act_fit(pricing_form, family = poisson(), offset = log(exposure), data = d,
            lambda = 0.05, max_coef = 50, threads = 2L))
  # Stored as the count it is, an integer (#82).
  expect_identical(fit$control$max_coef, 50L)
  rf <- act_refit(fit)
  expect_identical(rf$fit$threads, fit$threads)
  expect_identical(rf$fit$batch_size, 137L)
  expect_identical(rf$fit$control, fit$control)
  # The refit is held to the fit's own limit, not to the default 4000: a
  # fit's stored limit below its refit's coefficients refuses the refit, as
  # a fit above 4000 coefficients under a raised max_coef is refitted under
  # it (a 4002-coefficient fit takes about a minute, too long for a test).
  small <- fit
  small$control$max_coef <- 2
  expect_error(act_refit(small), class = "zuactglm_error_size")
  expect_error(act_relativities(small, 1), class = "zuactglm_error_size")
})

test_that("act_refit() refuses training data that changed but kept its row count (#74)", {
  withr::local_seed(9)
  n <- 2000L
  dd <- data.frame(f = factor(sample(letters[1:3], n, TRUE)), z = runif(n),
                   e = runif(n, 0.5, 1))
  dd$y <- rpois(n, dd$e * exp(-1 + c(a = 0, b = 0.4, c = 0.8)[as.character(dd$f)]))
  fit <- act_fit(y ~ t_nominal(f, penalty = "lasso"), family = poisson(),
                 offset = log(e), data = dd, lambda = 1e-3)
  ref <- act_refit(fit)
  # A column the model does not read may change.
  dd$z <- rev(dd$z)
  expect_identical(act_refit(fit)$coefficients, ref$coefficients)
  orig <- dd
  dd$y <- rpois(n, exp(-1)) # the response
  expect_error(act_refit(fit), class = "zuactglm_error_data")
  expect_error(act_relativities(fit, "f"), class = "zuactglm_error_data")
  expect_error(act_tariff(fit, withr::local_tempdir()), class = "zuactglm_error_data")
  dd <- orig
  dd$f[1:2] <- dd$f[2:1] # a term variable, if only two rows
  if (identical(dd$f, orig$f)) dd$f[1] <- setdiff(levels(dd$f), as.character(dd$f[1]))[1]
  expect_error(act_refit(fit), class = "zuactglm_error_data")
  dd <- orig
  dd$e[5] <- dd$e[5] * 1.5 # the offset
  expect_error(act_refit(fit), class = "zuactglm_error_data")
  dd <- orig
  expect_identical(act_refit(fit)$coefficients, ref$coefficients)
  # A stream that yields other rows of the same count is refused too.
  calls <- 0L
  parts <- split(orig, rep(1:2, each = n / 2))
  src <- function() {
    calls <<- calls + 1L
    if (calls == 1L) parts else rev(parts)
  }
  sfit <- act_fit(y ~ t_nominal(f, penalty = "lasso"), family = poisson(),
                  offset = log(e), data = src, lambda = 1e-3)
  expect_error(act_refit(sfit), class = "zuactglm_error_data")
})

test_that("the data fingerprint is FNV-1a-64 over a tagged byte stream (#74)", {
  le <- function(x, size) writeBin(x, raw(), size = size, endian = "little")
  len8 <- function(n) c(le(as.integer(n), 4L), as.raw(c(0, 0, 0, 0)))
  x <- c(1.5, -0, NA, 2^60)
  i <- c(3L, NA, -7L)
  bytes <- c(as.raw(14L), len8(4L), le(x, 8L), as.raw(13L), len8(3L), le(i, 4L))
  expect_identical(act_fingerprint(list(x, i)), act_fnv1a64(bytes))
  expect_identical(act_fingerprint(list()), "cbf29ce484222325")
})

test_that("act_refit() keeps a monotone fused term's bound on its groups (#78)", {
  withr::local_seed(29)
  n <- 1500L
  lv <- paste0("L", 1:4)
  a <- factor(sample(lv, n, TRUE, prob = c(0.4, 0.1, 0.4, 0.1)), levels = lv, ordered = TRUE)
  d <- data.frame(a = a, y = rpois(n, exp(-1 + c(0, 0.5, 0.35, 0.6)[as.integer(a)])))
  fit <- act_fit(y ~ t_fused(a, monotone = "increasing"), family = poisson(), data = d,
                 lambda = 10)
  g <- act_groups(fit)[[1]]
  expect_identical(g$group, 1:4) # four groups, no bound binds in the penalised fit
  expect_false(any(g$type == "constraint"))
  # The unbounded MLE on those groups is not increasing.
  d$g <- factor(g$group[match(as.character(d$a), g$level)])
  free <- glm_tight(y ~ g, family = poisson(), data = d)
  expect_lt(coef(free)[["g3"]], coef(free)[["g2"]])
  rf <- act_refit(fit)
  rel <- act_relativities(fit, "a")
  expect_true(all(diff(rel$relativity) >= 0))
  # Oracle: the bound ties groups 2 and 3, and the refit is glm() with them
  # merged, which is increasing; the refit meets its KKT conditions.
  d$h <- factor(c(1, 2, 2, 3)[as.integer(d$g)])
  tied <- glm_tight(y ~ h, family = poisson(), data = d)
  expect_true(all(diff(c(0, coef(tied)[-1])) > 0))
  expect_equal(unname(predict(rf$fit, d)), unname(tied$linear.predictors), tolerance = 1e-8)
  expect_kkt(rf$fit)
  expect_identical(unname(rf$at_bound), c(FALSE, FALSE, TRUE, FALSE))
  expect_equal(unname(rf$se[c(1, 2, 4)]), unname(summary(tied)$coefficients[, 2]),
               tolerance = 1e-8)
  # Standard errors of the tied groups are the merged level's.
  expect_equal(rf$se[[2]], rf$se[[3]], tolerance = 1e-12)
})

test_that("act_refit() of a fit whose data is gone is a data error (#84)", {
  d_gone <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 data = d_gone, lambda = 0.05)
  rm(d_gone)
  expect_error(act_refit(fit), class = "zuactglm_error_data")
  expect_error(act_relativities(fit, "a"), class = "zuactglm_error_data")
})

test_that("act_tariff() and act_compare() refit once per fit, reading a stream once (#101)", {
  d <- fused_pricing_fixture()
  withr::local_seed(101)
  d$b <- factor(sample(c("u", "v", "w"), nrow(d), TRUE))
  form <- y ~ t_fused(f) + t_nominal(b, penalty = "lasso")
  batches <- split(d, rep(1:4, length.out = nrow(d)))
  calls <- 0L
  src <- function() { calls <<- calls + 1L; batches }
  fit <- act_fit(form, family = poisson(), offset = log(exposure), data = src, lambda = 60)
  mem <- act_fit(form, family = poisson(), offset = log(exposure),
                 data = do.call(rbind, batches), lambda = 60)
  expect_identical(calls, 1L)
  # Two factor terms: one refit, so one more call of the source, not three.
  dir <- file.path(withr::local_tempdir(), "tariff")
  out <- act_tariff(fit, dir)
  expect_identical(calls, 2L)
  # The tables are those of act_relativities(), each refitting on its own.
  for (j in seq_along(out$document$tables))
    expect_identical(out$document$tables[[j]], act_relativities(mem, j))
  # act_compare() refits each fit once: two shared terms, two calls.
  calls <- 0L
  cmp <- act_compare(fit, fit, d)
  expect_identical(calls, 2L)
  expect_true(all(cmp$changes$status == "unchanged"))
  expect_setequal(cmp$changes$variable, c("f", "b"))
})
