# act_fit(): unpenalised GLM by IRLS over the C accumulation core.

act_parse_terms <- function(formula, env) {
  rhs <- formula[[length(formula)]]
  if (is.name(rhs)) abort_data("act_fit() needs terms built from t_*() constructors")
  flatten <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+")))
      c(flatten(e[[2]]), flatten(e[[3]])) else list(e)
  }
  parts <- flatten(rhs)
  lapply(parts, function(p) {
    if (!is.call(p) || !as.character(p[[1]]) %in%
        c("t_linear", "t_nominal", "t_inter", "t_fixed"))
      abort_data("each formula term must be a t_*() constructor")
    eval(p, envir = env)
  })
}

# A factor (with NAs) as one with an explicit "(missing)" level.
act_factor <- function(x, what) {
  if (is.character(x)) x <- factor(x)
  if (!is.factor(x)) abort_data(sprintf("%s must be a factor or character vector", what))
  if (anyNA(x)) {
    x <- as.character(x)
    x[is.na(x)] <- "(missing)"
    x <- factor(x)
  }
  x
}

# Level codes against a base: 0 for the base, 1..width in level order.
# Unseen levels are coded NA; act_fit() never meets one, predict() refuses it.
act_codes <- function(f, levels, base) {
  f <- as.character(f)
  f[is.na(f)] <- "(missing)"
  code <- match(f, setdiff(levels, base))
  code[is.na(code) & f %in% base] <- 0L
  storage.mode(code) <- "integer"
  code
}

# The base of a factor is its most-exposed level unless base = says otherwise.
act_base <- function(f, levels, weights, base) {
  if (!is.null(base)) {
    if (!base %in% levels) abort_data("base level is not a level of the factor")
    return(base)
  }
  exposure <- tapply(weights, as.character(f), sum)
  exposure[is.na(exposure)] <- 0
  levels[which.max(exposure[levels])]
}

# Build the encoded design for the kept rows. When structure is given (from a
# fit), levels and bases come from it and unseen factor levels are refused.
act_encode <- function(terms, structure, data, env, offset, weights) {
  n <- NROW(data)
  keep <- is.finite(offset) & is.finite(weights) & weights > 0
  dropped <- sum(!keep)

  specs <- list(list(kind = "linear", name = "(Intercept)",
                     values = rep(1, sum(keep)), penalty = "none", weight = 1,
                     bound = "none"))
  struct <- vector("list", length(terms))
  fixed_offset <- rep(0, sum(keep))
  for (i in seq_along(terms)) {
    tm <- terms[[i]]
    if (!tm$penalty %in% c("none", "lasso", "ridge"))
      abort_data("penalty must be \"none\", \"lasso\" or \"ridge\"")
    st <- if (is.null(structure)) NULL else structure[[i]]
    if (tm$kind == "linear") {
      x <- eval(tm$x, data, env)
      if (!is.numeric(x) || length(x) != n) abort_data("a linear term is one numeric column")
      if (anyNA(x)) {
        if (tm$na == "error")
          abort_data("missing value in a numeric term without na = \"level\"")
        miss <- is.na(x)
        x[miss] <- 0
        specs[[length(specs) + 1L]] <- list(
          kind = "linear", name = paste0(deparse(tm$x), "(missing)"),
          values = as.numeric(miss)[keep], penalty = "none", weight = 1, bound = "none")
      }
      specs[[length(specs) + 1L]] <- list(
        kind = "linear", name = deparse(tm$x), values = x[keep],
        penalty = tm$penalty, weight = tm$weight, bound = tm$bound)
    } else if (tm$kind == "nominal") {
      f <- act_factor(eval(tm$f, data, env), "a nominal term")
      levels <- if (is.null(st)) levels(f) else st$levels
      if (!is.null(st) && any(!as.character(f) %in% c(levels, NA)))
        abort_data(sprintf("newdata has a level unseen in the fit: %s", deparse(tm$f)))
      base <- if (is.null(st)) act_base(f, levels, weights, tm$base) else st$base
      struct[[i]] <- list(kind = "nominal", levels = levels, base = base)
      specs[[length(specs) + 1L]] <- list(
        kind = "nominal", name = deparse(tm$f), levels = levels, base = base,
        codes = act_codes(f[keep], levels, base), penalty = tm$penalty, weight = tm$weight)
    } else if (tm$kind == "inter") {
      f <- act_factor(eval(tm$f, data, env), "an interaction term")
      g <- act_factor(eval(tm$g, data, env), "an interaction term")
      lf <- if (is.null(st)) levels(f) else st$levels_f
      lg <- if (is.null(st)) levels(g) else st$levels_g
      if (!is.null(st) && (any(!as.character(f) %in% c(lf, NA)) ||
                           any(!as.character(g) %in% c(lg, NA))))
        abort_data("newdata has a level unseen in the fit")
      bf <- if (is.null(st)) act_base(f, lf, weights, NULL) else st$base_f
      bg <- if (is.null(st)) act_base(g, lg, weights, NULL) else st$base_g
      struct[[i]] <- list(kind = "inter", levels_f = lf, levels_g = lg,
                          base_f = bf, base_g = bg)
      specs[[length(specs) + 1L]] <- list(
        kind = "inter", name = paste(deparse(tm$f), deparse(tm$g), sep = ":"),
        levels_f = lf, levels_g = lg, base_f = bf, base_g = bg,
        left = act_codes(f[keep], lf, bf), right = act_codes(g[keep], lg, bg),
        penalty = tm$penalty, weight = tm$weight)
    } else if (tm$kind == "fixed") {
      f <- act_factor(eval(tm$f, data, env), "a fixed term")
      rel <- tm$relativities
      if (is.null(names(rel)) || !all(levels(f) %in% names(rel)))
        abort_data("t_fixed() relativities must be named by every level of the factor")
      fixed_offset <- fixed_offset + log(rel[as.character(f[keep])])
    }
  }

  widths <- integer(0); strides <- integer(0); offsets <- integer(0)
  k <- 0L
  for (s in specs) {
    w <- switch(s$kind, linear = 1L, nominal = length(s$levels) - 1L,
                inter = (length(s$levels_f) - 1L) * (length(s$levels_g) - 1L))
    st <- switch(s$kind, linear = -1L, nominal = 0L, inter = length(s$levels_g) - 1L)
    offsets <- c(offsets, k); widths <- c(widths, as.integer(w))
    strides <- c(strides, as.integer(st))
    k <- k + w
  }
  list(specs = specs, structure = struct, widths = widths, strides = strides,
       offsets = offsets, k = k, dropped = dropped, keep = keep,
       fixed_offset = fixed_offset)
}

# The batch the C core reads: list(per-term vectors, weights, responses).
act_batch <- function(enc, w, z) {
  cols <- lapply(enc$specs, function(s) {
    if (s$kind == "linear") s$values
    else if (s$kind == "nominal") s$codes
    else list(s$left, s$right)
  })
  list(cols, w, z)
}

# eta = offset + X beta from the sparse encoding, never a dense matrix.
# include_fixed adds the t_fixed() offsets (fitting yes, prediction no, as in
# predict.glm where the offset is not part of the prediction).
act_eta <- function(enc, beta, offset, include_fixed = TRUE) {
  eta <- offset + if (include_fixed) enc$fixed_offset else 0
  for (j in seq_along(enc$specs)) {
    s <- enc$specs[[j]]
    b0 <- enc$offsets[j]
    if (s$kind == "linear") {
      eta <- eta + beta[b0 + 1L] * s$values
    } else if (s$kind == "nominal") {
      sel <- s$codes > 0L
      eta[sel] <- eta[sel] + beta[b0 + s$codes[sel]]
    } else {
      col <- (s$left - 1L) * enc$strides[j] + (s$right - 1L)
      sel <- s$left > 0L & s$right > 0L
      eta[sel] <- eta[sel] + beta[b0 + col[sel] + 1L]
    }
  }
  eta
}

act_coef_names <- function(enc) {
  nms <- character(0)
  for (s in enc$specs) {
    if (s$kind == "linear") nms <- c(nms, s$name)
    else if (s$kind == "nominal") nms <- c(nms, paste0(s$name, " ", setdiff(s$levels, s$base)))
    else nms <- c(nms, paste0(
      s$name, " ",
      rep(setdiff(s$levels_f, s$base_f), each = length(s$levels_g) - 1L), ":",
      rep(setdiff(s$levels_g, s$base_g), times = length(s$levels_f) - 1L)))
  }
  nms
}

act_structure <- function(enc) enc$structure

#' Fit a generalised linear model
#'
#' Unpenalised IRLS over terms built from [t_linear()], [t_nominal()],
#' [t_inter()] and [t_fixed()], matching `stats::glm()` for the
#' corresponding `stats` families.
#'
#' @param formula terms of `t_*()` constructors, e.g.
#'   `y ~ t_linear(x) + t_nominal(f)`.
#' @param family a `stats` family (`poisson()`, `gaussian()`, `binomial()`,
#'   `Gamma()`) or [act_tweedie()].
#' @param data data frame the terms and offset are evaluated in.
#' @param offset offset on the link scale, e.g. `log(exposure)`.
#' @param weights prior weights. Rows with zero weight or a non-finite offset
#'   are dropped and counted in the fit.
#' @param max_coef maximum number of coefficients, refused with
#'   `zuactglm_error_size` before any allocation.
#' @param lambda penalty level; 0 (default) is the unpenalised fit.
#' @param maxit maximum IRLS iterations; non-convergence is
#'   `zuactglm_error_converge`.
#' @param tol relative deviance change for convergence.
#' @param inner_maxit maximum coordinate-descent sweeps per inner step.
#' @param inner_tol coordinate-descent step tolerance.
#' @return An `act_fit` object.
#' @export
act_fit <- function(formula, family = stats::gaussian(), data, offset = NULL, weights = NULL,
                    max_coef = 4000, lambda = 0, maxit = 50, tol = 1e-12,
                    inner_maxit = 1000L, inner_tol = 1e-12) {
  family <- act_family(family)
  if (!is.data.frame(data)) abort_data("data must be a data frame")
  env <- parent.frame()
  terms <- act_parse_terms(formula, env)
  n <- nrow(data)
  y <- eval(formula[[2]], data, env)
  weights_call <- substitute(weights)
  weights <- NULL
  if (is.matrix(y) && ncol(y) == 2L) { # binomial cbind(success, failure)
    if (is.null(weights_call)) weights <- y[, 2L] + y[, 1L]
    y <- y[, 1L] / (y[, 1L] + y[, 2L])
  }
  if (!is.numeric(y) || length(y) != n || anyNA(y))
    abort_data("the response must be a numeric vector without missing values")
  offset_call <- substitute(offset)
  if (is.null(offset_call)) {
    offset <- rep(0, n)
  } else {
    offset <- eval(offset_call, data, env)
    if (!is.numeric(offset) || length(offset) != n)
      abort_data("offset must be numeric, one per row")
  }
  if (is.null(weights_call)) {
    if (is.null(weights)) weights <- rep(1, n) # else set from the cbind response
  } else {
    weights <- eval(weights_call, data, env)
    if (!is.numeric(weights) || length(weights) != n || anyNA(weights))
      abort_data("weights must be numeric, one per row")
  }

  enc <- act_encode(terms, NULL, data, env, offset, weights)
  if (enc$k > max_coef)
    abort_size(sprintf("%d coefficients exceed max_coef = %d", enc$k, max_coef))
  if (enc$k == 0L) abort_data("the formula has no estimable columns")
  if (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda < 0)
    abort_data("lambda must be one non-negative number")

  # Per-coefficient penalty vectors and box bounds from the term specs.
  lasso <- rep(0, enc$k); ridge <- rep(0, enc$k)
  lo <- rep(-Inf, enc$k); hi <- rep(Inf, enc$k)
  for (j in seq_along(enc$specs)) {
    s <- enc$specs[[j]]
    width <- if (s$kind == "linear") 1L else if (s$kind == "nominal") length(s$levels) - 1L
      else (length(s$levels_f) - 1L) * (length(s$levels_g) - 1L)
    cols <- enc$offsets[j] + seq_len(width)
    if (identical(s$penalty, "lasso")) lasso[cols] <- lambda * s$weight
    if (identical(s$penalty, "ridge")) ridge[cols] <- lambda * s$weight
    if (identical(s$bound, "positive")) lo[cols] <- 0
    if (identical(s$bound, "negative")) hi[cols] <- 0
  }
  pen_dev <- function(beta, base_dev) {
    base_dev + sum(lasso * abs(beta)) + 0.5 * sum(ridge * beta^2)
  }

  keep <- enc$keep
  yk <- y[keep]; wk <- weights[keep]; ok <- offset[keep]
  init_env <- new.env(parent = baseenv())
  init_env$y <- yk; init_env$weights <- wk; init_env$nobs <- length(yk)
  init_env$etastart <- NULL; init_env$mustart <- NULL; init_env$start <- NULL
  init_env$family <- family
  eval(family$initialize, init_env)

  beta <- rep(0, enc$k)
  # Start from the family's mustart, as glm.fit does; the offset enters the
  # working response through `- ok`, not through the starting eta.
  eta0 <- family$linkfun(init_env$mustart)
  mu0 <- family$linkinv(eta0)
  bad <- !is.finite(mu0) | mu0 <= 0
  if (any(bad)) eta0[bad] <- family$linkfun(pmax(init_env$mustart, .Machine$double.eps))[bad]
  dev <- pen_dev(beta, sum(family$dev.resids(yk, family$linkinv(eta0), wk)))
  last_acc <- NULL
  converged <- FALSE
  it <- 0L
  repeat {
    it <- it + 1L
    eta <- if (it == 1L) eta0 else act_eta(enc, beta, ok)
    mu <- family$linkinv(eta)
    mu_eta <- family$mu.eta(eta)
    w <- wk * mu_eta^2 / family$variance(mu)
    # The offset is not a coefficient: the right-hand side works on z - offset.
    z <- eta + (yk - mu) / mu_eta - ok
    acc <- accumulate_blocks(enc$widths, enc$strides, list(act_batch(enc, w, z)))
    last_acc <- acc
    if (lambda == 0 && all(is.infinite(lo)) && all(is.infinite(hi))) {
      beta_new <- .Call(C_zag_solve, acc$hessian, acc$rhs)
      kkt <- 0
    } else {
      inner <- .Call(C_zag_inner, acc$hessian, acc$rhs, lasso, ridge, lo, hi,
                     inner_maxit, inner_tol)
      beta_new <- inner$beta
      kkt <- inner$kkt
    }
    # Line search on the penalised deviance; never accept an increase. The
    # first step comes from the family's mustart, which can sit below every
    # model point (saturated), so it is taken in full.
    t <- 1
    repeat {
      beta_try <- beta + t * (beta_new - beta)
      dev_try <- pen_dev(beta_try, sum(family$dev.resids(yk, family$linkinv(act_eta(enc, beta_try, ok)), wk)))
      if (it == 1L || dev_try <= dev) break
      if (t < 2^-30) { beta_try <- beta; dev_try <- dev; break }
      t <- t / 2
    }
    if (abs(dev_try - dev) < tol * (0.1 + abs(dev))) {
      beta <- beta_try; dev <- dev_try; converged <- TRUE; break
    }
    beta <- beta_try; dev <- dev_try
    if (it >= maxit) break
  }
  if (!converged) abort_converge(sprintf("IRLS did not converge in %d iterations", maxit))

  names(beta) <- act_coef_names(enc)
  structure(list(coefficients = beta, deviance = dev, family = family,
                 terms = terms, structure = enc$structure,
                 widths = enc$widths, strides = enc$strides, offsets = enc$offsets,
                 dropped = enc$dropped, n_iter = it, kkt = kkt, lambda = lambda,
                 hessian = last_acc$hessian, rhs = last_acc$rhs,
                 lasso = lasso, ridge = ridge, lower = lo, upper = hi,
                 call = match.call()),
            class = "act_fit")
}
