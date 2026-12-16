test_that("unpenalised fits match stats::glm on four families", {
  withr::local_seed(1)
  d <- fit_fixture()
  d$z <- rgamma(nrow(d), 2, 2)
  d$succ <- rbinom(nrow(d), 20, 0.2)

  f_pois <- act_fit(y ~ t_nominal(a) + t_nominal(b) + t_linear(x) + t_inter(a, b),
                    family = poisson(), offset = log(exposure), data = d)
  g_pois <- glm(y ~ a + b + x + a:b, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f_pois$deviance, g_pois$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_pois, d)), unname(g_pois$linear.predictors) - log(d$exposure), tolerance = 1e-8)

  f_gam <- act_fit(z ~ t_nominal(a) + t_linear(x), family = Gamma(), weights = exposure, data = d)
  g_gam <- glm(z ~ a + x, family = Gamma(), weights = exposure, data = d)
  expect_equal(f_gam$deviance, g_gam$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_gam, d)), unname(g_gam$linear.predictors), tolerance = 1e-8)

  f_gau <- act_fit(y ~ t_nominal(a) + t_nominal(b) + t_linear(x), family = gaussian(), data = d)
  g_gau <- glm(y ~ a + b + x, family = gaussian(), data = d)
  expect_equal(f_gau$deviance, g_gau$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_gau, d)), unname(g_gau$linear.predictors), tolerance = 1e-8)

  f_bin <- act_fit(cbind(succ, 20 - succ) ~ t_nominal(a) + t_linear(x), family = binomial(), data = d)
  g_bin <- glm(cbind(succ, 20 - succ) ~ a + x, family = binomial(), data = d)
  expect_equal(f_bin$deviance, g_bin$deviance, tolerance = 1e-8)
  expect_equal(unname(predict(f_bin, d)), unname(g_bin$linear.predictors), tolerance = 1e-8)
})

test_that("zero-exposure and zero-weight rows are dropped and counted", {
  d <- fit_fixture(200L, 7L)
  d$exposure[c(1, 2)] <- 0
  w <- rep(1, nrow(d)); w[3] <- 0
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                 offset = log(exposure), weights = w, data = d)
  expect_equal(fit$dropped, 3L)
  kept <- d[-c(1, 2, 3), ]
  g <- glm(y ~ a + x, family = poisson(), offset = log(exposure),
           weights = rep(1, nrow(kept)), data = kept)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
})

test_that("the base level is the most-exposed one unless base = says otherwise", {
  d <- fit_fixture(300L, 11L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = gaussian(), data = d)
  base <- fit$structure[[1]]$base
  expect_equal(base, names(which.max(tapply(rep(1, nrow(d)), d$a, sum))))
  # Same span as glm after releveling to that base.
  g <- glm(y ~ relevel(a, base) + x, family = gaussian(), data = d)
  expect_equal(unname(predict(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  fit2 <- act_fit(y ~ t_nominal(a, base = "c") + t_linear(x), family = gaussian(), data = d)
  expect_equal(fit2$structure[[1]]$base, "c")
  g2 <- glm(y ~ relevel(a, "c") + x, family = gaussian(), data = d)
  expect_equal(unname(predict(fit2, d)), unname(g2$linear.predictors), tolerance = 1e-8)
})

test_that("the default base has the most summed prior weight, not the most rows (#88)", {
  # Level a has the most rows and b the most weight; (missing) has more
  # weight than either, and is never the default base (D28).
  withr::local_seed(88)
  n <- c(a = 500L, b = 300L, c = 200L, "NA" = 150L)
  w <- c(a = 0.2, b = 1, c = 0.8, "NA" = 4)
  lv <- rep(names(n), n)
  d <- data.frame(f = factor(ifelse(lv == "NA", NA, lv), levels = c("a", "b", "c")),
                  w = unname(w[lv]) * stats::runif(length(lv), 0.9, 1.1))
  d$o <- factor(d$f, levels = levels(d$f), ordered = TRUE)
  d$y <- stats::rpois(nrow(d), d$w * exp(0.3 * (d$f %in% "c")))
  key <- ifelse(is.na(d$f), "(missing)", as.character(d$f))
  wsum <- tapply(d$w, key, sum)
  expect_identical(names(which.max(table(key))), "a")
  expect_identical(names(which.max(wsum)), "(missing)")
  expected <- names(which.max(wsum[names(wsum) != "(missing)"]))
  expect_identical(expected, "b")
  nom <- act_fit(y ~ t_nominal(f), family = poisson(), offset = log(w), weights = w, data = d)
  fus <- act_fit(y ~ t_fused(o), family = poisson(), offset = log(w), weights = w, data = d,
                 lambda = 1e-3)
  expect_identical(nom$structure[[1]]$base, expected)
  expect_identical(fus$structure[[1]]$base, expected)
  # Unit weights: the level with the most rows is the base.
  expect_identical(act_fit(y ~ t_nominal(f), family = poisson(), data = d)$structure[[1]]$base,
                   "a")
  # The nominal fit is glm() on the factor against that base.
  g <- glm(y ~ relevel(factor(key), expected), family = poisson(), offset = log(w),
           weights = w, data = d, control = glm.control(epsilon = 1e-12, maxit = 100))
  expect_equal(unname(coef(nom)[["(Intercept)"]]), unname(coef(g)[[1]]), tolerance = 1e-8)
  expect_equal(unname(predict(nom, d)), unname(g$linear.predictors - log(d$w)),
               tolerance = 1e-8)
})

test_that("a separable binomial with maxit = 2 is zuactglm_error_converge", {
  d <- data.frame(x = c(0, 0, 1, 1), y = c(0, 0, 1, 1))
  expect_error(
    act_fit(y ~ t_linear(x), family = binomial(), data = d, maxit = 2),
    class = "zuactglm_error_converge"
  )
})

test_that("a bad formula or response is zuactglm_error_data", {
  d <- fit_fixture(50L, 3L)
  expect_error(act_fit(y ~ x, data = d), class = "zuactglm_error_data")
  d2 <- d; d2$y[1] <- NA
  expect_error(act_fit(y ~ t_linear(x), data = d2), class = "zuactglm_error_data")
})

test_that("an integer linear column fits as its double (#34)", {
  withr::local_seed(34)
  n <- 300L
  d <- data.frame(xi = sample(50:150, n, TRUE), a = factor(sample(letters[1:3], n, TRUE)),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, d$exposure * exp(-3 + 0.01 * d$xi))
  d$xd <- as.double(d$xi)
  f_int <- act_fit(y ~ t_nominal(a) + t_linear(xi), family = poisson(),
                   offset = log(exposure), data = d)
  g <- glm(y ~ a + xi, family = poisson(), offset = log(exposure), data = d)
  expect_equal(f_int$deviance, g$deviance, tolerance = 1e-8)
  expect_equal(unname(f_int$coefficients[["xi"]]), unname(coef(g)[["xi"]]), tolerance = 1e-8)
  # Penalised, and through predict(): the same fit as the double column.
  f_i <- act_fit(y ~ t_nominal(a) + t_linear(xi, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 0.5)
  f_d <- act_fit(y ~ t_nominal(a) + t_linear(xd, penalty = "lasso"), family = poisson(),
                 offset = log(exposure), data = d, lambda = 0.5)
  expect_identical(unname(f_i$coefficients), unname(f_d$coefficients))
  expect_identical(predict(f_i, d), predict(f_d, d))
})

test_that("a cbind() binomial response multiplies the prior weights by its trials (#59)", {
  # The issue's reproduction, plus rows with no trials, which glm() gives
  # weight 0 and the fit drops and counts.
  withr::local_seed(6)
  n <- 500L
  x <- rnorm(n)
  m <- rpois(n, 5) + 1
  s <- rbinom(n, m, plogis(-0.5 + 0.7 * x))
  d <- data.frame(s, fl = m - s, x, pw = runif(n, 0.5, 2))
  d$s[1:3] <- 0
  d$fl[1:3] <- 0
  ctl <- glm.control(epsilon = 1e-14, maxit = 100)
  # glm() warns of nothing here: the counts are integers.
  f_w <- expect_no_warning(act_fit(cbind(s, fl) ~ t_linear(x), family = binomial(),
                                   data = d, weights = pw))
  g_w <- glm(cbind(s, fl) ~ x, family = binomial(), data = d, weights = pw, control = ctl)
  f_1 <- expect_no_warning(act_fit(cbind(s, fl) ~ t_linear(x), family = binomial(), data = d))
  g_1 <- glm(cbind(s, fl) ~ x, family = binomial(), data = d, control = ctl)
  for (cs in list(list(f_w, g_w), list(f_1, g_1))) {
    expect_equal(unname(coef(cs[[1]])), unname(coef(cs[[2]])), tolerance = 1e-8)
    expect_equal(cs[[1]]$deviance, cs[[2]]$deviance, tolerance = 1e-8)
    expect_identical(cs[[1]]$dropped, 3L)
    expect_equal(cs[[1]]$weight_sum, sum(cs[[2]]$prior.weights), tolerance = 1e-12)
  }
  # quasibinomial() reads the response the same way.
  f_q <- act_fit(cbind(s, fl) ~ t_linear(x), family = quasibinomial(), data = d, weights = pw)
  expect_equal(unname(coef(f_q)), unname(coef(g_w)), tolerance = 1e-8)
  # A proportion with fractional weights gets glm()'s warnings, once each,
  # whatever the engine's own starts, and a path of cold starts adds none.
  warnings_of <- function(expr) {
    seen <- character(0)
    withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    seen
  }
  d$prop <- d$s / m
  ref <- warnings_of(glm(prop ~ x, family = binomial(), data = d, weights = pw))
  expect_length(ref, 1L)
  expect_identical(warnings_of(act_fit(prop ~ t_linear(x), family = binomial(), data = d,
                                       weights = pw)), ref)
  expect_identical(warnings_of(act_fit(prop ~ t_linear(x, penalty = "lasso"),
                                       family = binomial(), data = d, weights = pw,
                                       lambda = "path", nlambda = 3L)), ref)
})

test_that("a response outside the family's domain is zuactglm_error_data (#83)", {
  withr::local_seed(83)
  n <- 50L
  d <- data.frame(x = rnorm(n))
  cnt <- rpois(n, 2)
  pos <- rgamma(n, 2)
  bin <- rbinom(n, 1, 0.5)
  cases <- list(
    list("poisson, a negative count", poisson(), c(-1, cnt[-1])),
    list("quasipoisson, a negative count", quasipoisson(), c(-1, cnt[-1])),
    list("Poisson, Inf", poisson(), c(Inf, cnt[-1])),
    list("Gamma, a zero", Gamma(), c(0, pos[-1])),
    list("Gamma(log), a negative amount", Gamma(link = "log"), c(-1, pos[-1])),
    list("inverse.gaussian, a zero", inverse.gaussian(), c(0, pos[-1])),
    list("binomial, above 1", binomial(), c(1.5, bin[-1])),
    list("binomial, below 0", binomial(), c(-0.1, bin[-1])),
    list("quasibinomial, above 1", quasibinomial(), c(1.5, bin[-1])),
    list("gaussian, Inf", gaussian(), c(Inf, pos[-1])),
    list("gaussian(log), no valid start", gaussian(link = "log"), c(0, pos[-1])),
    list("Tweedie, a negative amount", act_tweedie(1.5), c(-1, pos[-1])),
    list("Tweedie(NULL), a negative amount", act_tweedie(NULL), c(-1, pos[-1]))
  )
  for (cs in cases) {
    d$y <- cs[[3]]
    expect_error(act_fit(y ~ t_linear(x), family = cs[[2]], data = d),
                 class = "zuactglm_error_data", label = cs[[1]])
    # glm() refuses the same response (its Tweedie is statmod's, outside the
    # tests, so act_tweedie() stands in).
    expect_error(suppressWarnings(glm(y ~ x, family = cs[[2]], data = d)), label = cs[[1]])
  }
  # A cbind() response: counts must be finite and non-negative, and only a
  # binomial family reads one.
  d$s <- rbinom(n, 5, 0.4)
  d$f <- 5 - d$s
  d$neg <- c(-1, d$f[-1])
  d$inf <- c(Inf, d$f[-1])
  expect_error(act_fit(cbind(s, neg) ~ t_linear(x), family = binomial(), data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(cbind(s, inf) ~ t_linear(x), family = binomial(), data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(cbind(s, f) ~ t_linear(x), family = poisson(), data = d),
               class = "zuactglm_error_data")
  expect_error(act_fit(cbind(s, f, s) ~ t_linear(x), family = binomial(), data = d),
               class = "zuactglm_error_data")
  # A valid response still fits, and act_refit() checks data = as act_fit() does.
  d$y <- cnt
  fit <- act_fit(y ~ t_linear(x, penalty = "lasso"), family = poisson(), data = d,
                 lambda = 0.1)
  bad <- d
  bad$y[1] <- -1
  expect_error(act_refit(fit, data = bad), class = "zuactglm_error_data")
})

test_that("terms and the response are evaluated in the formula's environment (#75)", {
  withr::local_seed(17)
  n <- 1000L
  d <- data.frame(b = factor(sample(c("u", "v", "w"), n, TRUE)), x = runif(n, 0, 10))
  d$y <- rpois(n, exp(-0.5 + 0.1 * d$x))
  # The formula's own variables live in the function that built it.
  mkf <- function() {
    rel <- c(u = 1, v = 2, w = 0.5)
    brks <- c(-1, 3, 6, 11)
    resp <- function(v) v
    resp(y) ~ t_fixed(b, relativities = rel) + t_nominal(cut(x, brks))
  }
  rel <- c(u = 1, v = 1, w = 1) # a caller's variable of the same name
  resp <- function(v) v + 1
  fit <- act_fit(mkf(), poisson(), data = d)
  d$xc <- cut(d$x, c(-1, 3, 6, 11))
  g <- glm(y ~ xc, family = poisson(), offset = log(c(u = 1, v = 2, w = 0.5)[d$b]), data = d)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-10)
  # The same environment in predict() and act_refit(), from a frame that has
  # no brks.
  score <- function(f, nd) predict(f, nd)
  expect_equal(unname(score(fit, d)), unname(g$linear.predictors), tolerance = 1e-8)
  expect_equal(unname(score(act_refit(fit)$fit, d)), unname(g$linear.predictors),
               tolerance = 1e-8)
  rm(rel)
  expect_equal(act_fit(mkf(), poisson(), data = d)$deviance, g$deviance, tolerance = 1e-10)
})

test_that("unpenalised fits match glm() to 1e-8 on every family at the default tol (#123)", {
  # Gamma, inverse.gaussian, quasi(log, mu^2) and Tweedie under the log
  # link are Fisher scoring on a non-canonical link, which converges
  # linearly, at a rate set by the residuals: the mean here is not
  # log-linear in x and the responses are dispersed. A relative deviance
  # change of 1e-12 left those coefficients 1e-7 to 1e-6 from the optimum,
  # and glm() at epsilon = 1e-14 is itself 1e-8 to 1e-7 from it, hence
  # glm_tight().
  withr::local_seed(123)
  n <- 2000L
  d <- data.frame(x = rnorm(n), v = runif(n, -1, 1),
                  a = factor(sample(letters[1:4], n, TRUE, prob = c(0.4, 0.3, 0.2, 0.1))),
                  w = runif(n, 0.2, 3), one = 1, exposure = runif(n, 0.3, 1))
  eta <- 0.5 + 0.3 * d$x + 0.2 * d$x^2 - 0.4 * d$v + c(0, 0.2, -0.3, 0.5)[as.integer(d$a)]
  mu <- exp(eta)
  d$gau <- eta + rnorm(n)
  d$cnt <- rpois(n, d$exposure * mu)
  d$bin <- rbinom(n, 1, plogis(eta - 0.5))
  d$m <- rpois(n, 4) + 1L
  d$succ <- rbinom(n, d$m, plogis(eta - 0.5))
  d$fail <- d$m - d$succ
  d$gam <- rgamma(n, shape = 0.5, rate = 0.5 / mu)
  # Inverse Gaussian of shape 4 by Michael, Schucany and Haas (1976), on a
  # milder mean: its variance grows as the cube of the mean.
  m_ig <- exp(0.4 * eta - 0.2)
  y2 <- rnorm(n)^2
  r <- m_ig + m_ig^2 * y2 / 8 - m_ig / 8 * sqrt(16 * m_ig * y2 + m_ig^2 * y2^2)
  d$ig <- ifelse(runif(n) <= m_ig / (m_ig + r), r, m_ig^2 / r)
  N <- rpois(n, d$exposure * mu) # compound Poisson-gamma: Tweedie, 1 < p < 2
  d$tw <- vapply(N, function(k) if (k == 0) 0 else sum(rgamma(k, 0.5, 0.5)), 1)
  # Response, family, whether log(exposure) is the offset, prior weights
  # (none for binomial, where glm() warns of non-integer successes).
  cases <- list(
    gaussian = list("gau", gaussian(), FALSE, "w"),
    poisson = list("cnt", poisson(), TRUE, "w"),
    quasipoisson = list("cnt", quasipoisson(), TRUE, "w"),
    binomial = list("bin", binomial(), FALSE, "one"),
    cbind = list("cbind(succ, fail)", binomial(), FALSE, "one"),
    gamma_log = list("gam", Gamma(link = "log"), FALSE, "w"),
    inverse_gaussian_log = list("ig", inverse.gaussian(link = "log"), FALSE, "w"),
    quasi_log_mu2 = list("gam", quasi(link = "log", variance = "mu^2"), FALSE, "w"),
    tweedie = list("tw", act_tweedie(1.5), TRUE, "w")
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    d$off <- if (cs[[3]]) log(d$exposure) else 0
    d$pw <- d[[cs[[4]]]]
    f <- act_fit(stats::as.formula(paste(cs[[1]], "~ t_nominal(a) + t_linear(x) + t_linear(v)")),
                 family = cs[[2]], weights = pw, offset = off, data = d)
    base <- f$structure[[1]]$base
    g <- glm_tight(stats::as.formula(paste(cs[[1]], "~ relevel(a, base) + x + v")),
                   family = cs[[2]], weights = pw, offset = off, data = d)
    expect_true(g$converged, label = nm)
    # Every coefficient to 1e-8 relative, not only their mean difference.
    expect_lt(max(abs(coef(f) - coef(g)) / abs(coef(g))), 1e-8, label = nm)
    expect_equal(f$deviance, g$deviance, tolerance = 1e-10, label = nm)
  }
})

test_that("a Tweedie level of zero amounts converges, its column untested by the step (#123)", {
  # The level's coefficient runs off towards -Inf, and its IRLS weight with
  # it: once that weight is below double precision of the intercept's, the
  # step test of D47 skips it, and the other coefficients are the fit
  # without the level's rows.
  withr::local_seed(1231)
  n <- 2000L
  d <- data.frame(x = rnorm(n), exposure = runif(n, 0.5, 1),
                  v = factor(sample(paste0("m", 1:4), n, TRUE, prob = c(0.5, 0.3, 0.18, 0.02))))
  N <- rpois(n, d$exposure * exp(0.2 * d$x))
  d$y <- vapply(N, function(k) if (k == 0) 0 else sum(rgamma(k, 1, 1)), 1)
  d$y[d$v == "m4"] <- 0
  fit <- act_fit(y ~ t_nominal(v) + t_linear(x), act_tweedie(1.5), data = d,
                 offset = log(exposure))
  expect_lt(coef(fit)[["v m4"]], -30)
  rest <- droplevels(d[d$v != "m4", ])
  ref <- act_fit(y ~ t_nominal(v) + t_linear(x), act_tweedie(1.5), data = rest,
                 offset = log(exposure))
  expect_equal(coef(fit)[names(coef(ref))], coef(ref), tolerance = 1e-8)
  g <- glm_tight(y ~ relevel(v, "m1") + x, family = act_tweedie(1.5), data = rest,
                 offset = log(exposure))
  expect_equal(unname(coef(ref)), unname(coef(g)), tolerance = 1e-8)
})
