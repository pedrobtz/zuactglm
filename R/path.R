# Folds, the λ path accessor, the refit, and the Tweedie profile likelihood.

# Folds by group: a pure function of the key, so all rows of a policy land in
# one fold and the assignment does not depend on row order or a seed (§6.5).
# The key is taken as canonical text, so its storage does not move it: a
# number (integer or double) is its 17-significant-digit text, -0 that of 0,
# anything else its as.character() text in UTF-8 (#107, D20).
act_fold_keys <- function(group) {
  if (is.numeric(group)) {
    x <- as.double(group)
    x[!is.na(x) & x == 0] <- 0
    key <- act_format17(x)
  } else {
    key <- as.character(group)
  }
  key[is.na(key)] <- "NA"
  enc2utf8(key)
}

#' Cross-validation folds by group
#'
#' The fold of a key is FNV-1a-64 of its text's UTF-8 bytes, the hash's high
#' and low 32 bits combined by exclusive or, modulo `k`, plus 1: a pure
#' function of the key, the same in every session and on every platform. A
#' number's text is its 17 significant digits, as C's `printf("%.17g")`
#' writes them (R's own `sprintf()` gets the last digits wrong on Windows
#' arm64), so an integer and a double of the same value share a fold, and
#' `-0` is `0`; a factor's is its label, and other keys are taken by
#' [as.character()], in any encoding.
#'
#' @param group a vector of group keys, one per row.
#' @param k number of folds (>= 2).
#' @return Integer fold ids from 1 to `k`; a pure function of the key.
#' @examples
#' act_folds(c("A1", "B2", "C3", "A1"), k = 2)
#' folds <- act_folds(policies$policy_id, k = 5)
#' table(folds)
#' @family fitting
#' @export
act_folds <- function(group, k = 10L) {
  k <- act_check_count(k, "k", 2L)
  if (length(group) == 0L) {
    abort_data("group must not be empty")
  }
  # Each distinct key is hashed once, in C (#107).
  keys <- act_fold_keys(group)
  u <- unique(keys)
  .Call(C_zag_key_folds, u, k)[match(keys, u)]
}

#' The penalty path of a fit
#'
#' @param fit an `act_fit` object fitted with `lambda = "path"` or `"cv"`.
#' @return A list with `lambda`, `deviance` (the model's deviance at each
#'   \eqn{\lambda}{lambda}, as [stats::glm()] reports it), `objective` (the penalised objective
#'   the fit minimises, the deviance plus twice the penalty) and the
#'   coefficient matrix (rows = coefficients, columns = \eqn{\lambda}{lambda}), class `act_path`.
#' @examples
#' fit <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
#'   family = poisson(), offset = log(exposure), data = policies,
#'   lambda = "path", nlambda = 10)
#' path <- act_path(fit)
#' path$lambda
#' path$deviance
#' @family fitting
#' @export
act_path <- function(fit) {
  act_check_fit(fit, "act_path()")
  if (is.null(fit$path)) {
    abort_data("the fit has no path; use lambda = \"path\" or \"cv\"")
  }
  structure(
    list(
      lambda = fit$path$lambda,
      deviance = fit$path$deviance,
      objective = fit$path$objective,
      coefficients = fit$path$coefficients
    ),
    class = "act_path"
  )
}

# Log density of the Tweedie distribution with power p in (1, 2), mean mu
# and dispersion phi, one value per row (#55). It is the compound
# Poisson-gamma: N ~ Poisson(lambda) claims, lambda = mu^(2-p) / (phi (2-p)),
# each gamma with shape alpha = (2-p)/(p-1) and scale tau = phi (p-1)
# mu^(p-1). P(0) = exp(-lambda); for y > 0 the density is the series over
# N = j >= 1, whose log terms j c - lgamma(j + 1) - lgamma(j alpha) (c free
# of mu) are concave in j, with their largest near j = y^(2-p) / (phi (2-p))
# (Dunn and Smyth 2005). The series is summed from there outward on each
# side until a term is below e^-40 of that one, relative to it, so no term
# underflows and the window follows the data. A row whose mean or dispersion
# gives no finite series term has a NaN log density (#69).
act_tweedie_logdens <- function(y, mu, phi, p) {
  n <- length(y)
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  lam <- mu^(2 - p) / (phi * (2 - p))
  alpha <- (2 - p) / (p - 1)
  tau <- phi * (p - 1) * mu^(p - 1)
  out <- -lam
  i <- which(y > 0)
  cc <- log(lam[i]) + alpha * log(y[i] / tau[i])
  jm <- pmax(1, round(y[i]^(2 - p) / (phi[i] * (2 - p))))
  lw <- function(j, c) j * c - lgamma(j + 1) - lgamma(j * alpha)
  top <- lw(jm, cc)
  bad <- !is.finite(top)
  out[i[bad]] <- NaN
  i <- i[!bad]
  cc <- cc[!bad]
  jm <- jm[!bad]
  top <- top[!bad]
  if (!length(i)) {
    return(out)
  }
  yi <- y[i]
  s <- rep(1, length(i)) # the terms over the top one's, the top one itself first
  for (dir in c(1, -1)) {
    act <- seq_along(i)
    k <- 1
    repeat {
      j <- jm[act] + dir * k
      act <- act[j >= 1]
      j <- j[j >= 1]
      if (!length(act)) {
        break
      }
      rel <- lw(j, cc[act]) - top[act]
      s[act] <- s[act] + exp(rel)
      act <- act[rel > -40]
      if (!length(act)) {
        break
      }
      k <- k + 1
    }
  }
  out[i] <- -lam[i] - log(yi) - yi / tau[i] + top + log(s)
  out
}

# The Tweedie log-likelihood at power p, the dispersion profiled by
# Pearson's statistic with n - k degrees of freedom for k coefficients, as
# summary.glm() takes it. A prior weight w gives its row the dispersion
# phi / w. Chooses the power when act_tweedie(power = NULL) (D9, #55).
# y, mu and w are the fit's kept rows (#69).
act_tweedie_profile_ll <- function(y, mu, p, w, k) {
  phi <- sum(w * (y - mu)^2 / mu^p) / (length(y) - k)
  sum(act_tweedie_logdens(y, mu, phi / w, p))
}

# A refit's unpenalised term on the groups of a factor term: lab gives the
# group label of each of the term's levels (named by them), base the base's
# label and map_levels the labels in order. Its map starts from the raw
# levels: when the term is itself a refit's, its map is composed with lab,
# so a refit of a refit's fit still reads raw data. The raw base and the raw
# levels with no rows travel with it, so act_relativities() and act_tariff()
# of the refit's fit give a row per raw level, as of the fit (#79).
act_refit_term <- function(tm, st, kind, lab, base, map_levels) {
  if (is.null(tm$map)) {
    join <- act_join(st)
    map <- lab
    raw_base <- st$base
    raw_empty <- names(join)[unname(join) != names(join)]
  } else {
    map <- stats::setNames(unname(lab[unname(tm$map)]), names(tm$map))
    raw_base <- tm$raw_base
    raw_empty <- tm$raw_empty
  }
  structure(
    list(
      kind = kind,
      f = tm$f,
      monotone = if (is.null(tm$monotone)) "none" else tm$monotone,
      penalty = "none",
      weight = 1,
      base = base,
      map = map,
      map_levels = map_levels,
      raw_base = raw_base,
      raw_empty = raw_empty
    ),
    class = "act_term"
  )
}

#' Refit on the selected structure
#'
#' Fixes the structure of a penalised fit — levels merged by the lasso or
#' tied by a constraint are collapsed, nominal levels the lasso set to zero
#' are merged with the base, terms whose coefficients are all zero are
#' dropped, and a numeric term whose own coefficients are zero but whose
#' missing-value indicator (`na = "level"`) is not keeps the indicator alone
#' — and refits without penalty, so the published relativities are
#' unshrunk maximum-likelihood estimates on the chosen grouping.
#'
#' Standard errors are Wald, from the refit's Hessian, as
#' [stats::summary.glm()] gives them: the dispersion is 1 for [poisson()]
#' and [binomial()], and Pearson's statistic over n - k degrees of freedom
#' for every other family (the quasi families, gaussian, gamma, inverse
#' Gaussian and Tweedie). A monotone [t_spline()] keeps its bound in the
#' refit, and so does a monotone [t_fused()] term, refitted as a fused term
#' on its groups in level order, so its published relativities keep the
#' declared order; a step the bound holds at zero, or a signed [t_linear()]
#' coefficient held at its bound, is a constraint that binds, part of the
#' selected structure. It is held fixed in the covariance and not
#' counted in k, so the standard errors are those of `glm()` with the tied
#' basis columns merged, and `at_bound` flags the coefficient.
#'
#' The refit runs under the fit's own limits: its `max_coef`, iteration
#' limits and tolerances, thread count and batch size.
#'
#' The refit's collapsed terms map each raw level to its group, so
#' `predict()` on the refit's `fit` scores raw data. For a streamed fit the
#' batch source is called again and read through the same path as the
#' fit; a source that cannot be read again, or that no longer gives the
#' fit's kept rows, is refused with `zuactglm_error_data`. The fit keeps a
#' fingerprint (a 64-bit hash) of its kept rows' encoded terms, response,
#' weights and offset, and the training data re-read must match it: data
#' that kept its row count but changed a value the model reads, or a stream
#' that yields the same rows in another order, is refused too. Columns the
#' model does not read may change.
#'
#' @param fit an `act_fit` object with `lambda > 0`.
#' @param data optional data frame; defaults to the fit's training data (the
#'   data frame, or the batch source, the fit was called with). The fit's
#'   offset and weights are evaluated in it and must give one number per
#'   row, as in [act_fit()].
#' @return An `act_refit` object: `coefficients`, `se`, `vcov` (named by the
#'   coefficients), the `dispersion`, `at_bound` (one flag per coefficient),
#'   the underlying `fit`, and the `groups` the structure was fixed from.
#' @examples
#' fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20)
#' refit <- act_refit(fit)
#' cbind(estimate = refit$coefficients, se = refit$se)
#' @family fitting
#' @export
act_refit <- function(fit, data = NULL) {
  act_check_fit(fit, "act_refit()")
  # The call's arguments are evaluated where the fit was called, the terms
  # and the response in the formula's environment (#75).
  call_env <- if (is.null(fit$call_env)) environment() else fit$call_env
  env <- act_formula_env(fit$formula, call_env)
  own <- is.null(data)
  if (own) {
    if (is.null(fit$call_env)) {
      abort_data("the fit carries no training data; pass data =")
    }
    data <- act_eval(
      fit$call$data,
      NULL,
      call_env,
      paste(
        "the fit's data",
        act_term_label(fit$call$data),
        "(pass data =)"
      )
    )
    # A streamed fit's source is read again through the same assembly as the
    # fit (D6, #30); a source that cannot be read again is a data error.
    if (is.function(data)) {
      data <- tryCatch(
        act_collect_batches(data),
        zuactglm_error_data = function(e) {
          abort_data(paste0(
            "the fit's batch source could not be read again (",
            conditionMessage(e),
            "); pass data ="
          ))
        }
      )
    }
    if (!is.data.frame(data)) {
      abort_data(
        "the fit's data is not a data frame or a batch source; pass data ="
      )
    }
  }
  offset <- act_offset(fit$call$offset, data, call_env, nrow(data))
  weights <- if (is.null(fit$call$weights)) {
    rep(1, nrow(data))
  } else {
    act_prior_weights(
      act_eval(fit$call$weights, data, call_env, "the weights"),
      nrow(data)
    )
  }
  # The response and weights as the fit read them: a cbind() response's
  # trials in the weights (#59).
  resp <- act_response(
    act_eval(fit$formula[[2]], data, env, "the response"),
    weights,
    fit$family,
    quiet = TRUE
  )
  y <- resp$y
  weights <- resp$weights
  if (
    own && sum(is.finite(offset) & is.finite(weights) & weights > 0) != fit$nobs
  ) {
    abort_data("the fit's data no longer gives its kept rows; pass data =")
  }
  # The same count is not the same rows: the data re-read must give the fit
  # the design, response, weights and offset it was fitted on (#74, D37).
  if (own && !is.null(fit$fingerprint)) {
    enc0 <- tryCatch(
      act_encode(fit$terms, fit$structure, data, env, offset, weights),
      zuactglm_error_data = function(e) {
        abort_data(paste0(
          "the fit's data no longer gives its training rows (",
          conditionMessage(e),
          "); pass data ="
        ))
      }
    )
    k0 <- enc0$keep
    if (
      !identical(
        act_design_fingerprint(enc0, y[k0], weights[k0], offset[k0]),
        fit$fingerprint
      )
    ) {
      abort_data(paste(
        "the fit's data is not the data it was fitted on: its response,",
        "weights, offset or term variables changed; pass data ="
      ))
    }
  }

  groups <- act_groups(fit)
  coef <- fit$coefficients
  terms2 <- fit$terms
  for (i in seq_along(fit$terms)) {
    tm <- fit$terms[[i]]
    st <- fit$structure[[i]]
    nms <- act_term_names(tm, st)
    if (tm$kind == "fused") {
      g <- act_term_groups(tm, st, coef)
      if (length(unique(g$group)) <= 1L) {
        terms2[i] <- list(NULL)
        next
      } # fully fused: drop (#38: keep the slot)
      # The term is refitted on its groups; its map takes each raw level to
      # its group at encode time, so the data is never recoded (#30). A
      # monotone term stays a fused term on the groups, in level order, so
      # the refit keeps its bound, and a bound that binds there ties two
      # groups as a binding constraint (#78, D38); any other becomes
      # nominal.
      lab <- act_fused_group_labels(g)
      terms2[[i]] <- act_refit_term(
        tm,
        st,
        if (tm$monotone == "none") "nominal" else "fused",
        stats::setNames(lab, g$level),
        lab[g$level == st$base],
        unique(lab)
      )
    } else if (length(nms) && all(abs(coef[nms]) <= act_zero_tol)) {
      terms2[i] <- list(NULL) # lasso dropped the whole term; the slot stays (#38)
    } else if (
      tm$kind %in%
        c("linear", "spline") &&
        identical(st$na, "level") &&
        all(abs(coef[nms[-1L]]) <= act_zero_tol)
    ) {
      # The term's own coefficients are zero and its missing-value indicator
      # is not: the selected structure keeps the indicator alone (#58).
      terms2[[i]] <- structure(
        list(
          kind = "linear",
          x = tm$x,
          penalty = "none",
          weight = 1,
          na = "level",
          bound = "none",
          indicator_only = TRUE
        ),
        class = "act_term"
      )
    } else if (tm$kind == "nominal" && !identical(tm$penalty, "none")) {
      # A level the lasso set to zero is merged with the base (#25), through
      # the term's level map (#30), as is an empty level (#36).
      est <- act_est_levels(st)
      zero <- setdiff(est, st$base)[abs(coef[nms]) <= act_zero_tol]
      if (length(zero)) {
        join <- act_join(st)
        lab <- stats::setNames(
          ifelse(st$levels %in% zero, st$base, unname(join)),
          st$levels
        )
        terms2[[i]] <- act_refit_term(
          tm,
          st,
          "nominal",
          lab,
          st$base,
          setdiff(est, zero)
        )
      }
    }
  }
  terms2 <- terms2[!vapply(terms2, is.null, logical(1))]
  # The refit runs under the fit's own iteration limits, so a fit that
  # needed more sweeps than the default does not fail in its refit (#37),
  # and under its coefficient limit, threads and batch size (#71).
  ctl <- list(
    maxit = 100,
    tol = 1e-12,
    inner_maxit = 100000L,
    inner_tol = 1e-12,
    max_coef = 4000
  )
  ctl[names(fit$control)] <- fit$control
  fit2 <- act_engine(
    terms2,
    fit$family,
    y,
    data,
    offset,
    weights,
    env,
    lambda = 0,
    max_coef = ctl$max_coef,
    maxit = ctl$maxit,
    tol = ctl$tol,
    inner_maxit = ctl$inner_maxit,
    inner_tol = ctl$inner_tol,
    threads = fit$threads,
    batch_size = if (is.null(fit$batch_size)) 4096L else fit$batch_size,
    scale = !isFALSE(fit$scale),
    call = fit$call,
    call_env = call_env,
    hessian_at_fit = TRUE
  )
  fit2$formula <- fit$formula
  # Wald standard errors from the refit Hessian (§6.5, #61).
  enc2 <- act_encode(terms2, fit2$structure, data, env, offset, weights)
  # The encoding holds the kept rows only, so every row vector is cut to them.
  keep <- enc2$keep
  eta <- act_eta(enc2, fit2$coefficients, offset[keep], include_fixed = TRUE)
  mu <- fit2$family$linkinv(eta)
  # The solver's coordinates: the steps δ of a monotone spline, which the
  # refit keeps split-coded (D13), and β elsewhere. A coordinate held at its
  # bound is a constraint that binds, part of the selected structure (§6.5),
  # so the covariance is the free coordinates', with those held fixed.
  M <- fit2$map
  coord <- if (is.null(M)) fit2$coefficients else solve(M, fit2$coefficients)
  at_bound <- (is.finite(fit2$lower) &
    abs(coord - fit2$lower) <= act_zero_tol) |
    (is.finite(fit2$upper) & abs(coord - fit2$upper) <= act_zero_tol)
  free <- !at_bound
  # Pearson's dispersion over n - k degrees of freedom, k the free
  # coordinates, for every family but poisson and binomial, as summary.glm()
  # takes it.
  disp <- 1
  if (!fit2$family$family %in% c("poisson", "binomial")) {
    dof <- sum(keep) - sum(free)
    disp <- if (dof > 0) {
      sum(weights[keep] * (y[keep] - mu)^2 / fit2$family$variance(mu)) / dof
    } else {
      NaN
    }
  }
  k <- length(coord)
  vc <- matrix(0, k, k)
  # The Hessian at the refit's coefficients, not the last IRLS step's,
  # which is a step behind them (#61).
  H <- fit2$hessian_at_fit
  fit2$hessian_at_fit <- NULL
  vc[free, free] <- disp * solve(H[free, free, drop = FALSE])
  # In the β basis: Cov(β) = M Cov(δ) M'.
  vcov <- if (is.null(M)) vc else M %*% vc %*% t(M)
  nms <- names(fit2$coefficients)
  dimnames(vcov) <- list(nms, nms)
  se <- sqrt(diag(vcov))
  names(se) <- nms
  names(at_bound) <- nms
  structure(
    list(
      coefficients = fit2$coefficients,
      se = se,
      vcov = vcov,
      dispersion = disp,
      at_bound = at_bound,
      fit = fit2,
      groups = groups
    ),
    class = "act_refit"
  )
}
