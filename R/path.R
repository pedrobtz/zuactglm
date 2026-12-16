# Stage 5: folds, λ path accessor, refit, and the Tweedie profile likelihood.

# Folds by group: a pure function of the key, so all rows of a policy land in
# one fold and the assignment does not depend on row order or a seed (§6.5).
# The hash is a polynomial mod 2^31 - 1 over the key's bytes, exact in
# doubles and stable across sessions.
act_key_hash <- function(key) {
  p <- 2147483647
  h <- 0
  for (b in charToRaw(key)) h <- (h * 31 + as.numeric(b)) %% p
  h
}

#' Cross-validation folds by group
#'
#' @param group a vector of group keys, one per row.
#' @param k number of folds (>= 2).
#' @return Integer fold ids in `1..k`; a pure function of the key.
#' @export
act_folds <- function(group, k = 10L) {
  if (!is.numeric(k) || length(k) != 1 || !is.finite(k) || k < 2 || k != trunc(k))
    abort_data("k must be one integer >= 2")
  k <- as.integer(k)
  if (length(group) == 0L) abort_data("group must not be empty")
  unname(vapply(as.character(group), function(s) as.integer(act_key_hash(s) %% k + 1), integer(1)))
}

#' The λ path of a fit
#'
#' @param fit an `act_fit` object fitted with `lambda = "path"` or `"cv"`.
#' @return A list with `lambda`, `deviance` and the coefficient matrix
#'   (rows = coefficients, columns = λ), class `act_path`.
#' @export
act_path <- function(fit) {
  if (!inherits(fit, "act_fit")) abort_data("act_path() needs an act_fit object")
  if (is.null(fit$path)) abort_data("the fit has no path; use lambda = \"path\" or \"cv\"")
  structure(list(lambda = fit$path$lambda, deviance = fit$path$deviance,
                 coefficients = fit$path$coefficients),
            class = "act_path")
}

# Full Tweedie log-likelihood via the compound Poisson-gamma mixture, with
# the dispersion profiled by Pearson's chi-square. Chooses the power when
# act_tweedie(power = NULL) (D9). y, mu, weights are aligned kept rows.
act_tweedie_profile_ll <- function(y, mu, p, weights) {
  w <- if (is.null(weights)) rep(1, length(y)) else weights
  keep <- is.finite(w) & w > 0
  y <- y[keep]; mu <- mu[keep]; w <- w[keep]
  phi <- sum(w * (y - mu)^2 / mu^p) / (length(y) - 1L) # df per fitted mean approx
  a <- 1 / (2 - p)
  s <- phi * (2 - p)
  lam <- mu^(2 - p) / (phi * (2 - p))
  ll <- numeric(length(y))
  zero <- y == 0
  ll[zero] <- -lam[zero]
  if (any(!zero)) {
    yp <- y[!zero]; lamv <- lam[!zero]
    J <- 200L
    js <- seq_len(J)
    lpois <- outer(js, lamv, function(j, l) j * log(l) - l - lgamma(j + 1))
    for (i in seq_along(yp)) {
      lgam <- (js * a - 1) * log(yp[i]) - yp[i] / s - js * a * log(s) - lgamma(js * a)
      ll[!zero][i] <- log(sum(exp(lpois[, i] + lgam)))
    }
  }
  sum(w * ll)
}

#' Refit on the selected structure
#'
#' Fixes the structure of a penalised fit — levels merged by the lasso or
#' tied by a constraint are collapsed, nominal levels the lasso set to zero
#' are merged with the base, terms whose coefficients are all zero are
#' dropped, and a numeric term whose own coefficients are zero but whose
#' missing-value indicator (`na = "level"`) is not keeps the indicator alone
#' — and refits without penalty, so the published relativities are
#' unshrunk maximum-likelihood estimates on the chosen grouping (D5).
#' Standard errors are Wald from the refit's Hessian (Pearson dispersion for
#' gaussian, gamma and Tweedie).
#'
#' The refit's collapsed terms map each raw level to its group, so
#' `predict()` on the refit's `fit` scores raw data. For a streamed fit the
#' batch source is called again and read through the same path as the fit
#' (D6); a source that cannot be read again, or that no longer gives the
#' fit's kept rows, is refused with `zuactglm_error_data`.
#'
#' @param fit an `act_fit` object with `lambda > 0`.
#' @param data optional data frame; defaults to the fit's training data (the
#'   data frame, or the batch source, the fit was called with).
#' @return An `act_refit` object: `coefficients`, `se`, `vcov`, the underlying
#'   `fit`, and the `groups` the structure was fixed from.
#' @export
act_refit <- function(fit, data = NULL) {
  if (!inherits(fit, "act_fit")) abort_data("act_refit() needs an act_fit object")
  env <- if (is.null(fit$call_env)) environment() else fit$call_env
  own <- is.null(data)
  if (own) {
    if (is.null(fit$call_env)) abort_data("the fit carries no training data; pass data =")
    data <- eval(fit$call$data, envir = env)
    # A streamed fit's source is read again through the same assembly as the
    # fit (D6, #30); a source that cannot be read again is a data error.
    if (is.function(data)) data <- tryCatch(
      act_collect_batches(data),
      zuactglm_error = function(e) stop(e),
      error = function(e) abort_data(paste0(
        "the fit's batch source could not be read again (", conditionMessage(e),
        "); pass data =")))
    if (!is.data.frame(data))
      abort_data("the fit's data is not a data frame or a batch source; pass data =")
  }
  y <- eval(fit$formula[[2]], data, env)
  offset <- if (is.null(fit$call$offset)) rep(0, nrow(data)) else eval(fit$call$offset, data, env)
  weights <- if (is.null(fit$call$weights)) rep(1, nrow(data)) else eval(fit$call$weights, data, env)
  if (own && sum(is.finite(offset) & is.finite(weights) & weights > 0) != fit$nobs)
    abort_data("the fit's data no longer gives its kept rows; pass data =")

  groups <- act_groups(fit)
  coef <- fit$coefficients
  terms2 <- fit$terms
  for (i in seq_along(fit$terms)) {
    tm <- fit$terms[[i]]
    st <- fit$structure[[i]]
    nms <- act_term_names(tm, st)
    if (tm$kind == "fused") {
      g <- NULL
      for (gg in groups) if (length(gg) && all(gg$term == deparse(tm$f))) g <- gg
      if (is.null(g)) next
      if (length(unique(g$group)) <= 1L) { terms2[i] <- list(NULL); next } # fully fused: drop (#38: keep the slot)
      # The term becomes nominal on the groups; its map takes each raw level
      # to its group at encode time, so the data is never recoded (#30).
      base_grp <- as.character(g$group[g$level == st$base])
      terms2[[i]] <- structure(list(kind = "nominal", f = tm$f,
                                    penalty = "none", weight = 1, base = base_grp,
                                    map = stats::setNames(as.character(g$group), g$level),
                                    map_levels = as.character(sort(unique(g$group)))),
                               class = "act_term")
    } else if (length(nms) && all(abs(coef[nms]) <= 1e-8)) {
      terms2[i] <- list(NULL) # lasso dropped the whole term; the slot stays (#38)
    } else if (tm$kind %in% c("linear", "spline") && identical(st$na, "level") &&
               all(abs(coef[nms[-1L]]) <= 1e-8)) {
      # The term's own coefficients are zero and its missing-value indicator
      # is not: the selected structure keeps the indicator alone (#58).
      terms2[[i]] <- structure(list(kind = "linear", x = tm$x, penalty = "none", weight = 1,
                                    na = "level", bound = "none", indicator_only = TRUE),
                               class = "act_term")
    } else if (tm$kind == "nominal" && !identical(tm$penalty, "none")) {
      # A level the lasso set to zero is merged with the base (#25), through
      # the term's level map (#30), as is an empty level (#36).
      est <- act_est_levels(st)
      zero <- setdiff(est, st$base)[abs(coef[nms]) <= 1e-8]
      if (length(zero)) {
        join <- act_join(st)
        terms2[[i]] <- structure(list(kind = "nominal", f = tm$f,
                                      penalty = "none", weight = 1, base = st$base,
                                      map = stats::setNames(
                                        ifelse(st$levels %in% zero, st$base, unname(join)),
                                        st$levels),
                                      map_levels = setdiff(est, zero)),
                                 class = "act_term")
      }
    }
  }
  terms2 <- terms2[!vapply(terms2, is.null, TRUE)]
  # The refit runs under the fit's own iteration limits, so a fit that
  # needed more sweeps than the default does not fail in its refit (#37).
  ctl <- fit$control
  if (is.null(ctl)) ctl <- list(maxit = 50, tol = 1e-12, inner_maxit = 100000L, inner_tol = 1e-12)
  fit2 <- act_engine(terms2, fit$family, y, data, offset, weights, env,
                      lambda = 0, max_coef = 4000, maxit = ctl$maxit, tol = ctl$tol,
                      inner_maxit = ctl$inner_maxit, inner_tol = ctl$inner_tol,
                      call = fit$call, call_env = env)
  fit2$formula <- fit$formula
  # Wald standard errors from the refit Hessian, with Pearson dispersion for
  # the families that estimate one (§6.5).
  enc2 <- act_encode(terms2, fit2$structure, data, env, offset, weights)
  # The encoding holds the kept rows only, so every row vector is cut to them.
  keep <- enc2$keep
  eta <- act_eta(enc2, fit2$coefficients, offset[keep], include_fixed = TRUE)
  mu <- fit2$family$linkinv(eta)
  disp <- 1
  if (fit2$family$family %in% c("gaussian", "Gamma", "Tweedie")) {
    df <- sum(keep) - length(fit2$coefficients)
    disp <- sum(weights[keep] * (y[keep] - mu)^2 / fit2$family$variance(mu)) / df
  }
  vcov <- disp * solve(fit2$hessian)
  se <- sqrt(diag(vcov))
  names(se) <- names(fit2$coefficients)
  structure(list(coefficients = fit2$coefficients, se = se, vcov = vcov,
                 fit = fit2, groups = groups),
            class = "act_refit")
}
