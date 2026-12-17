# t_fixed() terms: relativities set outside the model enter as an offset of
# log(relativities) (§4.2, §5.1; #43).

test_that("the reproduction in #43 fits, equal to glm() with the offset (#43)", {
  withr::local_seed(43)
  d <- data.frame(y = rpois(50, 1), x = rnorm(50), f = factor(sample(c("u", "w"), 50, TRUE)))
  rel <- c(u = 1, w = 1.5)
  fit <- act_fit(y ~ t_linear(x) + t_fixed(f, c(u = 1, w = 1.5)), poisson(), data = d)
  g <- glm_tight(y ~ x, family = poisson(), offset = log(rel[as.character(f)]), data = d)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-8)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  expect_length(coef(fit), 2L) # a fixed term has no estimated column
})

test_that("a fixed term with an offset and other terms equals glm(), in memory and streamed (#43)", {
  withr::local_seed(431)
  n <- 800L
  d <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE)),
                  ncd = factor(sample(c("0", "1", "2"), n, TRUE), levels = c("0", "1", "2")),
                  x = rnorm(n), exposure = runif(n, 0.3, 1))
  d$ncd[1:15] <- NA
  rel <- c("0" = 1, "1" = 0.8, "2" = 0.65, "(missing)" = 1.1)
  key <- as.character(d$ncd)
  key[is.na(key)] <- "(missing)" # not a column of d, which glm() would read first
  d$y <- rpois(n, 0.4 * d$exposure * rel[key] * exp(0.3 * d$x + 0.4 * (d$a == "q")))
  form <- y ~ t_nominal(a) + t_linear(x) + t_fixed(ncd, rel)
  fit <- act_fit(form, poisson(), offset = log(exposure), data = d)
  d$a2 <- relevel(d$a, ref = fit$structure[[1]]$base)
  g <- glm_tight(y ~ a2 + x, family = poisson(), offset = log(exposure) + log(rel[key]), data = d)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-8)
  expect_equal(fit$deviance, g$deviance, tolerance = 1e-8)
  f_str <- act_fit(form, poisson(), offset = log(exposure), data = stream_of(d))
  expect_identical(coef(f_str), coef(fit))
  expect_identical(f_str$deviance, fit$deviance)
  # Gamma severity, a family whose IRLS quantities are formed in C, and a
  # gaussian one whose are not.
  d$sev <- rgamma(n, shape = 2, rate = 2 / (100 * rel[key] * exp(0.2 * d$x)))
  fg <- act_fit(sev ~ t_linear(x) + t_fixed(ncd, rel), Gamma(link = "log"), data = d)
  gg <- glm_tight(sev ~ x, family = Gamma(link = "log"), offset = log(rel[key]), data = d)
  expect_equal(unname(coef(fg)), unname(coef(gg)), tolerance = 1e-8)
  d$z <- 1 + d$x + log(rel[key]) + rnorm(n)
  fz <- act_fit(z ~ t_linear(x) + t_fixed(ncd, rel), gaussian(), data = d)
  gz <- glm_tight(z ~ x, family = gaussian(), offset = log(rel[key]), data = d)
  expect_equal(unname(coef(fz)), unname(coef(gz)), tolerance = 1e-8)
})

test_that("a penalised fit with a fixed term is the fit with the fixed offset (#43)", {
  withr::local_seed(432)
  n <- 1200L
  d <- data.frame(pol = paste0("p", sample(1:80, n, TRUE)),
                  a = factor(sample(c("p", "q", "r", "s"), n, TRUE)),
                  f = factor(sample(letters[1:5], n, TRUE), ordered = TRUE),
                  ncd = factor(sample(c("u", "w"), n, TRUE, prob = c(.3, .7))),
                  x = rnorm(n), exposure = runif(n, 0.3, 1))
  rel <- c(u = 1, w = 3)
  d$y <- rpois(n, 0.3 * d$exposure * rel[as.character(d$ncd)] *
                 exp(0.3 * d$x + 0.5 * (d$a == "q") + 0.2 * as.integer(d$f)))
  d$off <- log(d$exposure) + log(rel[as.character(d$ncd)])
  pen <- y ~ t_nominal(a, penalty = "lasso") + t_fused(f) + t_linear(x, penalty = "lasso")
  form <- y ~ t_nominal(a, penalty = "lasso") + t_fused(f) + t_linear(x, penalty = "lasso") +
    t_fixed(ncd, rel)
  fit <- act_fit(form, poisson(), offset = log(exposure), data = d, lambda = "path",
                 nlambda = 5L)
  ref <- act_fit(pen, poisson(), offset = off, data = d, lambda = "path", nlambda = 5L)
  # The §6.4 weights and λ_max come from the null fit with the fixed offset.
  expect_equal(fit$scale_weights, ref$scale_weights, tolerance = 1e-12)
  expect_equal(fit$path$lambda, ref$path$lambda, tolerance = 1e-12)
  expect_equal(fit$path$coefficients, ref$path$coefficients, tolerance = 1e-10)
  expect_kkt(fit)
  # λ_max by hand: max |Σ x (y − μ0)| / w over the penalised columns, μ0 the
  # intercept-only fit with both offsets (a nominal level's column is its
  # indicator; π its share of the null IRLS weight μ0).
  mu0 <- exp(d$off) * sum(d$y) / sum(exp(d$off))
  pi <- tapply(mu0, d$a, sum) / sum(mu0)
  lev <- setdiff(levels(d$a), fit$structure[[1]]$base)
  ga <- vapply(lev, function(l) abs(sum((d$y - mu0)[d$a == l])) / sqrt(pi[[l]] * (1 - pi[[l]])),
               numeric(1))
  expect_gte(fit$path$lambda[1], max(ga) * (1 - 1e-10))
  cv <- act_fit(form, poisson(), offset = log(exposure), data = d, lambda = "cv", group = pol,
                k = 3L, nlambda = 4L)
  cv_ref <- act_fit(pen, poisson(), offset = off, data = d, lambda = "cv", group = pol,
                    k = 3L, nlambda = 4L)
  expect_equal(cv$cv$deviance, cv_ref$cv$deviance, tolerance = 1e-10)
  expect_equal(unname(coef(cv)), unname(coef(cv_ref)), tolerance = 1e-10)
  # The refit keeps the fixed term: glm() on the selected structure with the
  # fixed offset.
  r <- act_refit(cv)
  r_ref <- act_refit(cv_ref)
  expect_equal(unname(r$coefficients), unname(r_ref$coefficients), tolerance = 1e-8)
  expect_equal(unname(r$se), unname(r_ref$se), tolerance = 1e-8)
  expect_true(any(vapply(r$fit$terms, function(tm) tm$kind == "fixed", TRUE)))
})

test_that("act_tariff() refuses a fitted t_fixed() term and writes nothing (#43)", {
  withr::local_seed(433)
  n <- 300L
  d <- data.frame(a = factor(sample(c("p", "q"), n, TRUE)),
                  ncd = factor(sample(c("u", "w"), n, TRUE)), exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.3 * d$exposure)
  fit <- act_fit(y ~ t_nominal(a) + t_fixed(ncd, c(u = 1, w = 0.7)), poisson(),
                 offset = log(exposure), data = d, lambda = 0.1)
  dir <- file.path(withr::local_tempdir(), "tariff")
  expect_error(act_tariff(fit, dir), class = "zuactglm_error_data")
  expect_snapshot(act_tariff(fit, dir), error = TRUE)
  expect_false(dir.exists(dir))
})

test_that("a fixed term's relativities are named by every level, positive and finite (#43)", {
  withr::local_seed(434)
  d <- data.frame(y = rpois(60, 1), f = factor(sample(c("u", "w"), 60, TRUE)))
  for (rel in list(c(u = 1), c(u = 1, w = 0), c(u = 1, w = -2), c(u = 1, w = Inf),
                   c(u = 1, w = NA), c(1, 2), list(u = 1, w = 2)))
    expect_error(act_fit(y ~ t_fixed(f, rel), poisson(), data = d),
                 class = "zuactglm_error_data")
  d$f[1] <- NA # a missing value is the (missing) level, which needs its own relativity
  expect_error(act_fit(y ~ t_fixed(f, c(u = 1, w = 2)), poisson(), data = d),
               class = "zuactglm_error_data")
  fit <- act_fit(y ~ t_fixed(f, c(u = 1, w = 2, "(missing)" = 3)), poisson(), data = d)
  rel <- c(u = 1, w = 2, "(missing)" = 3)
  key <- ifelse(is.na(d$f), "(missing)", as.character(d$f))
  g <- glm_tight(y ~ 1, family = poisson(), offset = log(rel[key]), data = d)
  expect_equal(unname(coef(fit)), unname(coef(g)), tolerance = 1e-8)
})

test_that("the fixed offset of an encoding is unnamed, as the linear predictor is (#43)", {
  withr::local_seed(435)
  d <- data.frame(y = rpois(40, 1), f = factor(sample(c("u", "w"), 40, TRUE)), x = rnorm(40))
  terms <- zuactglm:::act_parse_terms(y ~ t_linear(x) + t_fixed(f, c(u = 1, w = 2)),
                                      environment())
  enc <- zuactglm:::act_encode(terms, NULL, d, environment(), rep(0, 40), rep(1, 40))
  expect_null(names(enc$fixed_offset))
  eta <- zuactglm:::act_eta(enc, c(0.1, 0.2), rep(0, 40))
  expect_null(names(eta))
  expect_equal(eta, 0.1 + 0.2 * d$x + log(c(u = 1, w = 2)[as.character(d$f)]),
               ignore_attr = TRUE, tolerance = 1e-15)
})

test_that("a Tweedie power chosen by profile likelihood counts the fixed term (#43)", {
  withr::local_seed(436)
  n <- 150L
  d <- data.frame(x = rnorm(n), ncd = factor(sample(c("u", "w"), n, TRUE)))
  rel <- c(u = 1, w = 2)
  d$off <- log(rel[as.character(d$ncd)])
  mu <- exp(0.5 + 0.3 * d$x + d$off)
  cnt <- rpois(n, mu / 2)
  d$y <- vapply(cnt, function(k) sum(rgamma(k, shape = 2, rate = 1)), numeric(1))
  fit <- act_fit(y ~ t_linear(x) + t_fixed(ncd, rel), act_tweedie(NULL), data = d)
  ref <- act_fit(y ~ t_linear(x), act_tweedie(NULL), offset = off, data = d)
  expect_equal(fit$tweedie$loglik, ref$tweedie$loglik, tolerance = 1e-8)
  expect_identical(fit$tweedie$power, ref$tweedie$power)
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-8)
})

test_that("predict() includes the fixed relativities, rates per unit exposure (#46)", {
  withr::local_seed(46)
  n <- 900L
  d <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE)),
                  f = factor(sample(c("u", "w", "z"), n, TRUE)),
                  x = rnorm(n), exposure = runif(n, 0.3, 1))
  rel <- c(u = 1, w = 1.7, z = 0.6)
  d$y <- rpois(n, 0.4 * d$exposure * rel[as.character(d$f)] * exp(0.3 * d$x + 0.4 * (d$a == "q")))
  form <- y ~ t_nominal(a) + t_linear(x) + t_fixed(f, rel)
  fit <- act_fit(form, poisson(), offset = log(exposure), data = d)
  d$a2 <- relevel(d$a, ref = fit$structure[[1]]$base)
  g <- glm_tight(y ~ a2 + x, family = poisson(),
                 offset = log(exposure) + log(rel[as.character(d$f)]), data = d)
  eta_g <- unname(predict(g, type = "link")) - log(d$exposure)
  expect_equal(predict(fit, d, type = "link"), eta_g, tolerance = 1e-8)
  expect_equal(predict(fit, d, type = "response"), exp(eta_g), tolerance = 1e-8)
  expect_equal(predict(fit, d, type = "relativity"),
               exp(eta_g - unname(coef(g)[1])), tolerance = 1e-8)
  # the fixed relativity is in the prediction: one level against another
  d2 <- d[1:2, ]
  d2[, "a"] <- d2$a[1]; d2$x <- d2$x[1]; d2$f <- factor(c("u", "w"), levels = levels(d$f))
  expect_equal({ r <- unname(predict(fit, d2, type = "relativity")); r[2] / r[1] }, 1.7, tolerance = 1e-8)
  # score equations of the unpenalised fit: predicted total equals observed
  lift <- act_lift(fit, d)
  expect_equal(sum(lift$lift$predicted), sum(d$y), tolerance = 1e-8)
  # streamed: identical predictions
  f_str <- act_fit(form, poisson(), offset = log(exposure), data = stream_of(d))
  for (ty in c("link", "response", "relativity"))
    expect_identical(predict(f_str, d, type = ty), predict(fit, d, type = ty))
})
