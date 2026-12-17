# The fitting engine behind act_fit(): encoding, §6.4 scaling, split-coding
# map, one IRLS fit, the λ path with warm starts, and grouped CV selection.

# Whether this process is a fork of the one that loaded the package, by its
# process id against the one recorded at load, in C (#108, D14). parallel's
# isChild() is not exported.
act_forked <- function() .Call(C_zag_forked)

# Resolve the thread count: threads = argument, else the option, else the
# OpenMP maximum, capped by OMP_THREAD_LIMIT, by _R_CHECK_LIMIT_CORES_ (2) and
# to 1 in a forked child (D14, §4.4).
act_resolve_threads <- function(threads) {
  info <- .Call(C_zag_thread_info)
  cap <- info$omp_max_threads
  lim <- suppressWarnings(as.integer(Sys.getenv("OMP_THREAD_LIMIT", "")))
  if (!is.na(lim) && lim >= 1L) {
    cap <- min(cap, lim)
  }
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) {
    cap <- min(cap, 2L)
  }
  if (act_forked()) {
    cap <- 1L
  }
  if (is.null(threads)) {
    threads <- getOption("zuactglm.threads")
  }
  if (is.null(threads)) {
    return(max(1L, cap))
  }
  if (
    !is.numeric(threads) ||
      length(threads) != 1 ||
      !is.finite(threads) ||
      threads < 1 ||
      threads != trunc(threads) ||
      threads > .Machine$integer.max
  ) {
    abort_data("threads must be one positive integer")
  }
  max(1L, min(as.integer(threads), cap))
}

# The family's starting means, from its initialize evaluated as glm.fit()
# evaluates it. Its error is the response outside the family's domain, or
# a response it cannot start from, and so a data error (#83). The engine
# reads a cbind() response as proportions with the trials in the weights
# (#59), where a binomial's initialize warns of non-integer successes that
# glm() would not; act_response() has already run it once on the response
# as given, as glm() does, so quiet mutes the engine's own calls.
act_initialize <- function(family, y, weights, quiet = TRUE) {
  env <- new.env(parent = baseenv())
  env$y <- y
  env$weights <- weights
  env$nobs <- NROW(y)
  env$etastart <- NULL
  env$mustart <- NULL
  env$start <- NULL
  env$family <- family
  tryCatch(
    if (quiet) {
      suppressWarnings(eval(family$initialize, env))
    } else {
      eval(family$initialize, env)
    },
    zuactglm_error = function(e) stop(e),
    error = function(e) {
      abort_data(sprintf(
        "the response does not suit the %s family: %s",
        family$family,
        conditionMessage(e)
      ))
    }
  )
  env$mustart
}

# Intercept-only IRLS: returns the null fit's IRLS weights (the exposure
# shares π of §6.4) and fitted values. Not converging in maxit steps is an
# error, as for every iteration limit (D12, #37).
act_null_fit <- function(family, yk, wk, offk, maxit = 50L) {
  eta <- family$linkfun(act_initialize(family, yk, wk))
  converged <- FALSE
  for (it in seq_len(maxit)) {
    mu <- family$linkinv(eta)
    mu_eta <- family$mu.eta(eta)
    w <- wk * mu_eta^2 / family$variance(mu)
    z <- eta + (yk - mu) / mu_eta - offk
    alpha <- sum(w * z) / sum(w)
    eta_new <- alpha + offk
    # A non-finite step is not a fit (D12, #66), and would fail the test
    # below with a base error.
    if (!all(is.finite(eta_new))) {
      abort_converge(
        "the intercept-only fit reached a non-finite linear predictor"
      )
    }
    if (max(abs(eta_new - eta)) < 1e-10 * (0.1 + max(abs(eta)))) {
      eta <- eta_new
      converged <- TRUE
      break
    }
    eta <- eta_new
  }
  if (!converged) {
    abort_converge(sprintf(
      "the intercept-only fit did not converge in %d iterations",
      maxit
    ))
  }
  # The IRLS weights and the intercept at the converged linear predictor.
  mu <- family$linkinv(eta)
  mu_eta <- family$mu.eta(eta)
  w <- wk * mu_eta^2 / family$variance(mu)
  alpha <- sum(w * (eta + (yk - mu) / mu_eta - offk)) / sum(w)
  list(w = w, mu = mu, eta = eta, alpha = alpha)
}

# A column of the design that is zero on every kept row has no rows to
# estimate its coefficient from: a linear term whose values are all 0, or a
# spline basis column whose span holds no value (user knots). Like a factor
# term with fewer than two levels with rows (D25), it is a data error, never
# a zero diagonal for the solver (D40, #66). Empty factor levels and empty
# indicators are never columns (D25, D33).
act_check_columns <- function(enc) {
  for (s in enc$specs[-1L]) {
    if (s$kind == "linear" && !any(s$values != 0)) {
      abort_data(sprintf(
        "the linear term %s is zero on every kept row",
        s$name
      ))
    }
    if (
      s$kind == "spline" && length(s$block) && any(colSums(s$block != 0) == 0)
    ) {
      abort_data(sprintf(
        paste(
          "a basis column of the spline term %s is zero on every kept",
          "row: its knots leave a span with no values"
        ),
        s$name
      ))
    }
  }
}

# Subset an encoding to kept-row indices (for CV folds).
act_subset_enc <- function(enc, idx) {
  enc$specs <- lapply(enc$specs, function(s) {
    if (s$kind == "linear") {
      s$values <- s$values[idx]
    } else if (s$kind == "spline") {
      s$block <- s$block[idx, , drop = FALSE]
    } else {
      s$codes <- s$codes[idx]
    } # nominal, fused and interaction codes
    s
  })
  enc$fixed_offset <- enc$fixed_offset[idx]
  enc
}

# The empty-level rule (D25) applied to one CV training fold (#36): a level
# with rows in the data but none in the fold's training rows joins as the
# rule says, by the fold's own exposure, and the §6.4 weights stay the full
# data's. The join is held in the solver: a joined nominal level or
# interaction cell, or a level of a fused term the fit does not split-code,
# is pinned at zero; a split-coded fused term pins the step inside the joined
# group. fill() then gives each joined level its target's coefficient, so
# the validation rows score as the rule prices them. A fold whose training
# rows lack a term's base cannot estimate the term and is refused.
act_fold_joins <- function(enc, mapped, tr, wk, fold) {
  pinned <- rep(FALSE, enc$k)
  copies <- list()
  for (j in seq_along(enc$specs)) {
    s <- enc$specs[[j]]
    # A linear column that is zero on every training row of the fold, such
    # as a numeric term's missing-value indicator with no missing value
    # there, is pinned at 0: its validation rows are priced with the column
    # at 0, as an empty indicator is (D33, #68), and the solver never meets
    # its zero diagonal (D40, #66). The intercept is never zero.
    if (j > 1L && s$kind == "linear" && !any(s$values[tr] != 0)) {
      pinned[enc$offsets[j] + 1L] <- TRUE
    }
    if (!s$kind %in% c("nominal", "fused", "inter")) {
      next
    }
    width <- enc$widths[j]
    codes <- s$codes[tr]
    if (s$kind != "inter" && !any(codes == 0L)) {
      abort_data(sprintf(
        "the base level %s of %s has no rows in cross-validation training fold %d",
        s$base,
        s$name,
        fold
      ))
    }
    n <- tabulate(codes, nbins = width)
    if (all(n > 0L)) {
      next
    }
    cols <- enc$offsets[j] + seq_len(width)
    if (s$kind == "fused") {
      lev <- setdiff(s$levels, s$base) # code i is lev[i]
      at <- match(c(s$base, lev), s$levels)
      w <- tapply(wk[tr], factor(codes, levels = 0:width), sum)
      w[is.na(w)] <- 0
      ex <- list(n = integer(length(s$levels)), w = numeric(length(s$levels)))
      ex$n[at] <- c(sum(codes == 0L), n)
      ex$w[at] <- unname(as.vector(w))
      join <- act_join_levels("fused", s$levels, s$base, ex)
      to <- act_codes(unname(join[lev]), s$levels, s$base)
    } else {
      to <- ifelse(n == 0L, 0L, seq_len(width))
    }
    moved <- which(to != seq_len(width))
    if (s$kind == "fused" && mapped[j]) {
      # δ of lev[i] is its step toward the base: held at zero when that
      # step stays inside a joined group. A fold whose training rows have
      # no missing value so pins γ, and (missing) joins the base (D28, #41).
      nb <- s$levels[act_fused_toward_base(s$levels, s$base)]
      pinned[cols[unname(join[lev]) == unname(join[nb])]] <- TRUE
    } else {
      pinned[cols[moved]] <- TRUE
    }
    copies[[length(copies) + 1L]] <- list(
      from = cols[moved],
      to = ifelse(to[moved] > 0L, cols[pmax(to[moved], 1L)], 0L)
    )
  }
  if (!any(pinned)) {
    return(list(pinned = NULL, fill = identity))
  }
  fill <- function(beta) {
    for (cp in copies) {
      b <- numeric(length(cp$from))
      b[cp$to > 0L] <- beta[cp$to[cp$to > 0L]]
      beta[cp$from] <- b
    }
    beta
  }
  list(pinned = pinned, fill = fill)
}

# FNV-1a-64, in C, over a list of numeric, integer or logical vectors, each
# tagged with its type and length (#74).
act_fingerprint <- function(parts) .Call(C_zag_hash, parts)

# The fingerprint of a fit's training design (#74, D37): the encoded columns
# the C core reads, the fixed terms' offsets, and the kept rows' response,
# prior weights and offset. Two data sets with the same fingerprint give the
# fit the same equations, whatever else they hold.
act_design_fingerprint <- function(enc, yk, wk, offk) {
  act_fingerprint(c(
    act_cols(enc),
    list(
      as.double(enc$fixed_offset),
      as.double(yk),
      as.double(wk),
      as.double(offk)
    )
  ))
}


# Which terms the solver split-codes (D13): a fused term that is penalised
# or monotone, and a monotone spline. The solver works on their steps δ, so
# the Hessian is mapped once per outer step, at O(K²) cost. A path or CV fit
# is penalised at every λ it visits, so its fused terms are split-coded like
# a single-λ fit's (#35).
act_mapped_terms <- function(enc, penalised) {
  vapply(
    seq_along(enc$specs),
    function(j) {
      s <- enc$specs[[j]]
      if (s$kind == "fused") {
        (penalised && !identical(s$penalty, "none")) || s$monotone != "none"
      } else if (s$kind == "spline") {
        s$monotone != "none"
      } else {
        FALSE
      }
    },
    logical(1)
  )
}

# The per-coefficient penalty multipliers at λ = 1 and the box bounds, in the
# solver space: lasso and ridge (one per coordinate), quad (a spline's ridge
# on its second differences, K x K, or NULL without one), lo and hi, and
# lasso_mask, the coordinates of lasso terms. unit_w holds the §6.4 unit
# weights and mapped the split-coded terms.
act_penalty_vectors <- function(enc, mapped, unit_w) {
  lasso_unit <- rep(0, enc$k)
  ridge_unit <- rep(0, enc$k)
  lo <- rep(-Inf, enc$k)
  hi <- rep(Inf, enc$k)
  quad_unit <- NULL
  if (
    any(vapply(
      enc$specs,
      function(s) s$kind == "spline" && !identical(s$penalty, "none"),
      logical(1)
    ))
  ) {
    quad_unit <- matrix(0, enc$k, enc$k)
    for (j in which(vapply(
      enc$specs,
      function(s) s$kind == "spline",
      logical(1)
    ))) {
      s <- enc$specs[[j]]
      if (identical(s$penalty, "none")) {
        next
      }
      w <- enc$widths[j]
      # Second differences of the full B-spline coefficient vector, whose
      # first (dropped) coefficient is 0, times the term's scale squared
      # (D30, #57); on δ, the first differences, when the term is monotone.
      D <- diff(diag(w + 1L), differences = 2L)[, -1L, drop = FALSE]
      L <- if (mapped[j]) {
        matrix(as.integer(lower.tri(diag(w), diag = TRUE)), w, w)
      } else {
        diag(w)
      }
      cols <- (enc$offsets[j] + 1L):(enc$offsets[j] + w)
      Q <- s$weight * unit_w[cols[1L]]^2 * crossprod(D %*% L)
      quad_unit[cols, cols] <- quad_unit[cols, cols] + Q
    }
  }
  lasso_mask <- rep(FALSE, enc$k)
  for (j in seq_along(enc$specs)) {
    s <- enc$specs[[j]]
    cols <- enc$offsets[j] + seq_len(enc$widths[j])
    u <- unit_w[cols]
    if (identical(s$penalty, "lasso")) {
      lasso_unit[cols] <- s$weight * u
      lasso_mask[cols] <- TRUE
    }
    # A ridge penalises the standardised coefficient β·u, so its multiplier
    # is weight·u², as glmnet's standardize = TRUE scales it (D19, #121); a
    # spline's ridge is on its second differences, scaled by s² (D30).
    if (identical(s$penalty, "ridge") && s$kind != "spline") {
      ridge_unit[cols] <- s$weight * u^2
    }
    if (identical(s$bound, "positive")) {
      lo[cols] <- 0
    }
    if (identical(s$bound, "negative")) {
      hi[cols] <- 0
    }
    if (s$kind == "fused" && s$monotone != "none") {
      below <- act_fused_below_base(s$levels, s$base)
      up <- if (s$monotone == "increasing") !below else below # δ >= 0 columns
      # γ of (missing) (up NA) has no monotone bound (D28, #41).
      lo[cols[up %in% TRUE]] <- 0
      hi[cols[up %in% FALSE]] <- 0
    }
    if (s$kind == "spline" && s$monotone == "increasing") {
      lo[cols] <- 0
    }
    if (s$kind == "spline" && s$monotone == "decreasing") hi[cols] <- 0
  }
  list(
    lasso = lasso_unit,
    ridge = ridge_unit,
    quad = quad_unit,
    lo = lo,
    hi = hi,
    lasso_mask = lasso_mask
  )
}

# The context every IRLS fit of one act_engine() call shares: the family
# and its C kernels, the split-coding map M (NULL when no term is mapped),
# the penalty vectors of act_penalty_vectors() and the controls.
act_irls_context <- function(
  family,
  M,
  pv,
  maxit,
  tol,
  inner_maxit,
  inner_tol,
  threads,
  batch_size
) {
  list(
    family = family,
    # Poisson and Gamma with the log link have their means, deviance and
    # working values formed in C, to the bit as their R functions form them
    # and without R's intermediate vectors (#39).
    fam_code = act_family_code(family),
    # Under a log link mu.eta is linkinv itself, so the means serve as
    # d mu / d eta and are not computed twice (#39).
    mu_eta_is_mu = identical(family$mu.eta, family$linkinv),
    use_map = !is.null(M),
    M = M,
    lasso_unit = pv$lasso,
    ridge_unit = pv$ridge,
    quad_unit = pv$quad,
    lo = pv$lo,
    hi = pv$hi,
    lasso_mask = pv$lasso_mask,
    maxit = maxit,
    tol = tol,
    inner_maxit = inner_maxit,
    inner_tol = inner_tol,
    # IRLS stops on the deviance test alone when the link is canonical, where
    # it is Newton's method and converges quadratically; otherwise (Fisher
    # scoring, which converges linearly) the step must also be small. A
    # deviance change of tol leaves the coefficients about sqrt(tol) from the
    # optimum, so the step test asks for 1e-4 of that (D47, #123).
    step_tol = if (act_canonical_link(family)) NULL else 1e-4 * sqrt(tol),
    threads = threads,
    batch_size = batch_size
  )
}

# Coefficients from solver space (β = M δ) and back. Products in C, not
# through the BLAS, whose spinning worker threads compete with the fit's own
# (#39).
act_beta_of <- function(ctx, x) {
  if (ctx$use_map) .Call(C_zag_matvec, ctx$M, as.double(x)) else x
}
act_beta_in <- function(ctx, b) {
  if (ctx$use_map) as.vector(solve(ctx$M, b)) else as.numeric(b)
}

# The family's means, deviance and domain check, in C for the families
# act_family_code() names.
act_fam_mu <- function(ctx, eta) {
  if (is.null(ctx$fam_code)) {
    ctx$family$linkinv(eta)
  } else {
    .Call(C_zag_family_mu, ctx$fam_code, eta, as.integer(ctx$threads))
  }
}
act_fam_dev <- function(ctx, y, mu, wt) {
  sum(
    if (is.null(ctx$fam_code)) {
      ctx$family$dev.resids(y, mu, wt)
    } else {
      .Call(C_zag_family_dev, ctx$fam_code, y, mu, wt, as.integer(ctx$threads))
    }
  )
}
# The family's domain of the linear predictor and the means, as glm.fit()
# checks them; the log-link means formed in C are always valid (#66).
act_fam_valid <- function(ctx, eta, mu) {
  if (!is.null(ctx$fam_code)) {
    return(TRUE)
  }
  family <- ctx$family
  (is.null(family$valideta) || isTRUE(family$valideta(eta))) &&
    (is.null(family$validmu) || isTRUE(family$validmu(mu)))
}

# The IRLS quadratic at eta and mu, in the solver's space: its Hessian H and
# right-hand side g, so that H c - g is the gradient of deviance / 2 at the
# coefficients c of eta. One pass over the rows.
act_irls_quadratic <- function(ctx, enc_x, yk_x, wk_x, base_x, eta, mu) {
  family <- ctx$family
  if (is.null(ctx$fam_code)) {
    mu_eta <- if (ctx$mu_eta_is_mu) mu else family$mu.eta(eta)
    w <- wk_x * mu_eta^2 / family$variance(mu)
    z <- eta + (yk_x - mu) / mu_eta - base_x
  } else {
    wz <- .Call(
      C_zag_family_wz,
      ctx$fam_code,
      yk_x,
      wk_x,
      base_x,
      eta,
      mu,
      as.integer(ctx$threads)
    )
    w <- wz[[1L]]
    z <- wz[[2L]]
  }
  acc <- act_accumulate_rows(enc_x, w, z, ctx$batch_size, threads = ctx$threads)
  if (!ctx$use_map) {
    return(list(H = acc$hessian, g = acc$rhs))
  }
  mq <- .Call(C_zag_map_quadratic, ctx$M, acc$hessian, acc$rhs)
  list(H = mq[[1L]], g = mq[[2L]])
}

# One IRLS fit at a given λ in solver space, from beta_start.
# pinned (CV folds only) marks solver coordinates held at zero: the joins
# of levels a fold's training rows lack (#36).
# A warm start (the previous λ's solution on a path or in a CV fold, the
# path's solution at the chosen λ, or start =) begins IRLS at its own
# linear predictor, so its first step is line-searched like every other
# and a nearby solution needs few steps (#39). A cold start, or a warm one
# whose penalised deviance is not finite, begins at the family's starting
# values, as glm() does, and takes its first step whole. from is the
# previous λ's result when beta_start is its beta (a path or a CV fold):
# its linear predictor, means and deviance are reused rather than computed
# again, and its last quadratic, accumulated one IRLS step before it
# converged, serves the first step, so that step needs no pass over the
# rows (#39).
act_irls <- function(
  ctx,
  enc_x,
  yk_x,
  wk_x,
  offk_x,
  lam,
  beta_start,
  pinned = NULL,
  warm = FALSE,
  from = NULL
) {
  family <- ctx$family
  lo <- ctx$lo
  hi <- ctx$hi
  tol <- ctx$tol
  inner_tol <- ctx$inner_tol
  inner_maxit <- ctx$inner_maxit
  threads <- ctx$threads
  # The working response is taken net of the offset and the fixed terms
  # alike, so the coefficients never absorb a fixed relativity (#43).
  base_x <- as.double(offk_x + enc_x$fixed_offset)
  if (!is.null(ctx$fam_code)) {
    # The C kernels take doubles; an integer response converts exactly.
    yk_x <- as.double(yk_x)
    wk_x <- as.double(wk_x)
  }
  la <- lam * ctx$lasso_unit
  ri <- lam * ctx$ridge_unit
  qu <- if (is.null(ctx$quad_unit) || lam == 0) NULL else lam * ctx$quad_unit
  # Penalised deviance for the line search: twice the objective the inner
  # solver minimises (0.5 b'Hb - g'b approximates deviance / 2), so a step
  # the inner solver takes is a descent step here too.
  pen <- function(b, base_dev) {
    p <- sum(la * abs(b)) + 0.5 * sum(ri * b^2)
    if (!is.null(qu)) {
      p <- p + 0.5 * sum(b * .Call(C_zag_matvec, qu, as.double(b)))
    }
    base_dev + 2 * p
  }
  beta <- beta_start
  cold <- TRUE
  if (warm) {
    if (is.null(from)) {
      eta <- act_eta_at(enc_x, act_beta_of(ctx, beta), base_x, threads)
      mu <- act_fam_mu(ctx, eta)
      base_dev <- act_fam_dev(ctx, yk_x, mu, wk_x)
    } else {
      eta <- from$eta
      mu <- from$mu
      base_dev <- from$base_dev
    }
    dev <- pen(beta, base_dev)
    cold <- !is.finite(dev) || !act_fam_valid(ctx, eta, mu)
  }
  if (cold) {
    mustart <- act_initialize(family, yk_x, wk_x)
    eta <- family$linkfun(mustart)
    mu0 <- family$linkinv(eta)
    bad <- !is.finite(mu0) | mu0 <= 0
    if (any(bad)) {
      eta[bad] <- family$linkfun(pmax(mustart, .Machine$double.eps))[bad]
    }
    mu <- family$linkinv(eta)
    dev <- pen(beta, sum(family$dev.resids(yk_x, mu, wk_x)))
  }
  converged <- FALSE
  it <- 0L
  H <- NULL
  g <- NULL
  kkt <- 0
  repeat {
    it <- it + 1L
    if (it == 1L && !cold && !is.null(from)) {
      H <- from$H
      g <- from$g
    } else {
      # eta and mu are the current coefficients' (the line search's last
      # trial, or the start's), so no pass over the rows is repeated.
      q <- act_irls_quadratic(ctx, enc_x, yk_x, wk_x, base_x, eta, mu)
      H <- q$H
      g <- q$g
    }
    if (
      is.null(pinned) &&
        !ctx$use_map &&
        lam == 0 &&
        all(is.infinite(lo)) &&
        all(is.infinite(hi))
    ) {
      beta_new <- .Call(C_zag_solve, H, g)
      if (!all(is.finite(beta_new))) {
        abort_converge("the IRLS step gave a non-finite coefficient")
      }
      kkt <- 0
    } else {
      # Warm start from the current coefficients: successive IRLS steps
      # change the quadratic little, so far fewer sweeps are needed than
      # from zero (#37).
      inner <- if (is.null(pinned)) {
        .Call(
          C_zag_inner,
          H,
          g,
          qu,
          la,
          ri,
          lo,
          hi,
          inner_maxit,
          inner_tol,
          beta
        )
      } else {
        fr <- which(!pinned)
        .Call(
          C_zag_inner,
          H[fr, fr, drop = FALSE],
          g[fr],
          if (is.null(qu)) NULL else qu[fr, fr, drop = FALSE],
          la[fr],
          ri[fr],
          lo[fr],
          hi[fr],
          inner_maxit,
          inner_tol,
          beta[fr]
        )
      }
      # A non-finite coefficient is never converged: its quadratic was not
      # finite (D12, #66).
      if (!all(is.finite(inner$beta))) {
        abort_converge("coordinate descent gave a non-finite coefficient")
      }
      if (!inner$converged) {
        abort_converge(sprintf(
          "coordinate descent did not converge in inner_maxit = %d sweeps",
          inner_maxit
        ))
      }
      beta_new <- inner$beta
      if (!is.null(pinned)) {
        beta_new <- numeric(length(beta))
        beta_new[fr] <- inner$beta
      }
      kkt <- inner$kkt
    }
    step <- 1
    repeat {
      beta_try <- beta + step * (beta_new - beta)
      eta_try <- act_eta_at(enc_x, act_beta_of(ctx, beta_try), base_x, threads)
      mu_try <- act_fam_mu(ctx, eta_try)
      base_try <- act_fam_dev(ctx, yk_x, mu_try, wk_x)
      dev_try <- pen(beta_try, base_try)
      # A step to a non-finite deviance, or to a linear predictor or means
      # outside the family's domain, is halved, as glm.fit() halves it; the
      # cold first step too (#66).
      valid <- is.finite(dev_try) && act_fam_valid(ctx, eta_try, mu_try)
      # An increase below the convergence tolerance is round-off: take the
      # full step, so the returned beta solves the stored inner system and
      # its KKT conditions hold.
      if (
        valid && ((cold && it == 1L) || dev_try <= dev + tol * (0.1 + abs(dev)))
      ) {
        break
      }
      # No step lowers the penalised deviance: the fit has not converged,
      # and returning the current coefficients would say it had (D12, #37).
      if (step < 2^-30) {
        abort_converge(
          if (valid) {
            "the IRLS line search found no step that lowers the penalised deviance"
          } else {
            "the IRLS line search found no step with a finite deviance and means in the family's domain"
          }
        )
      }
      step <- step / 2
    }
    # Converged when the relative change of the penalised deviance is below
    # tol, as glm.fit() tests it, and, for a non-canonical link, the whole
    # step moves no coefficient c_j by more than
    # (step_tol + inner_tol) * (|c_j| + s_j) (D47, #123, #103). s_j is the
    # coefficient that moves the linear predictor by one in IRLS-weighted
    # root mean square, sqrt(H_11 / H_jj) for the intercept's H_11, at
    # most 1; a column whose IRLS weight is below the double precision of
    # the intercept's, a level whose means have run off to the family's
    # floor (a Tweedie level of zero amounts), is not tested, as its step
    # moves no mean. inner_tol is the inner solver's own resolution, which
    # is relative in the same way (D26, #103).
    small_step <- is.null(ctx$step_tol) ||
      {
        hd <- diag(H)
        s_j <- pmin(1, sqrt(H[1L, 1L] / hd))
        s_j[!(hd > .Machine$double.eps * H[1L, 1L])] <- Inf
        all(
          abs(beta_new - beta) <=
            ctx$step_tol *
              (abs(beta_new) + s_j) +
              inner_tol * (abs(beta_new) + s_j)
        )
      }
    if (
      is.finite(dev) &&
        abs(dev_try - dev) < tol * (0.1 + abs(dev)) &&
        small_step
    ) {
      beta <- beta_try
      dev <- dev_try
      converged <- TRUE
      eta <- eta_try
      mu <- mu_try
      base_dev <- base_try
      break
    }
    beta <- beta_try
    dev <- dev_try
    eta <- eta_try
    mu <- mu_try
    if (it >= ctx$maxit) break
  }
  if (!converged) {
    abort_converge(sprintf("IRLS did not converge in %d iterations", ctx$maxit))
  }
  list(
    beta = beta,
    dev = dev,
    it = it,
    kkt = kkt,
    H = H,
    g = g,
    la = la,
    ri = ri,
    qu = qu,
    eta = eta,
    mu = mu,
    base_dev = base_dev
  )
}

# λ_max (D44, #122): the smallest λ at which every lasso coordinate is
# zero, max |g_j| / m_j over the lasso coordinates, m_j their multiplier,
# the term's weight times w_j (#77), and g the gradient of deviance / 2 at
# the restricted fit: the lasso coordinates held at 0 and every other one
# fitted, the unpenalised terms freely, as glmnet fits its
# penalty.factor = 0 columns, and the ridge terms (a spline's default ridge
# included) under their ridge at λ itself. The §6.4 weights stay those of
# the intercept-only fit, null.
act_lambda_max <- function(ctx, enc, yk, wk, offk, null) {
  lasso_unit <- ctx$lasso_unit
  quad_unit <- ctx$quad_unit
  pen <- ctx$lasso_mask & lasso_unit > 0
  # A ridge term is penalised, but it is never zero at any λ, so a model
  # whose penalties are all ridges has no λ_max to start a path from (#106).
  if (!any(pen)) {
    abort_data(paste(
      "the lambda path needs at least one lasso term with a positive weight: it starts at",
      "lambda_max, the smallest lambda at which every lasso coefficient is zero, and a",
      "ridge penalty sets no coefficient to zero; fit a ridge-only model at a numeric lambda"
    ))
  }
  y0 <- yk
  w0 <- wk
  if (!is.null(ctx$fam_code)) {
    y0 <- as.double(y0)
    w0 <- as.double(w0)
  }
  base0 <- as.double(offk + enc$fixed_offset)
  grad_max <- function(eta, mu, coef) {
    q <- act_irls_quadratic(ctx, enc, y0, w0, base0, eta, mu)
    g <- .Call(C_zag_matvec, q$H, as.double(coef)) - q$g
    max(abs(g[pen]) / lasso_unit[pen])
  }
  # Only the intercept free: the restricted fit is the null fit.
  if (all(pen[-1L])) {
    return(grad_max(null$eta, null$mu, c(null$alpha, rep(0, enc$k - 1L))))
  }
  # Each restricted fit starts from the last one's coefficients.
  last <- NULL
  h <- function(lam) {
    res <- act_irls(
      ctx,
      enc,
      yk,
      wk,
      offk,
      lam,
      if (is.null(last)) rep(0, enc$k) else last,
      pinned = pen,
      warm = !is.null(last)
    )
    last <<- res$beta
    grad_max(res$eta, res$mu, res$beta)
  }
  if (
    !any(ctx$ridge_unit[!pen] > 0) &&
      (is.null(quad_unit) || !any(quad_unit != 0))
  ) {
    return(h(0))
  }
  # With a ridge term h depends on λ, and λ_max is the root of
  # φ(λ) = h(λ) - λ, positive below it and not above it. The search starts
  # at the intercept-only gradient's λ, takes one fixed-point step λ = h(λ)
  # from it, then doubles or halves until φ changes sign, and closes the
  # bracket by regula falsi in its Illinois form, to 1e-10 relative. It
  # never fits at λ = 0, where a ridge term with a level that has no claims
  # has no finite fit. The upper end is returned, where φ ≤ 0: every lasso
  # coordinate is zero there. h stays bounded as λ grows, the ridge terms
  # tending to their null space, so the loop limits guard against a failure
  # no data is known to reach.
  phi <- function(lam) h(lam) - lam
  b <- grad_max(null$eta, null$mu, c(null$alpha, rep(0, enc$k - 1L)))
  if (!(b > 0)) {
    b <- 1
  } # no gradient at the intercept-only fit: any start serves
  fb <- phi(b)
  if (fb > 0) {
    a <- b
    fa <- fb
    b <- a + fa
    fb <- phi(b)
    for (i in seq_len(64L)) {
      if (fb <= 0) {
        break
      }
      a <- b
      fa <- fb
      b <- 2 * b
      fb <- phi(b)
    }
    if (fb > 0) {
      abort_converge("no lambda that zeroes every lasso coefficient was found")
    }
  } else {
    a <- b + fb # h(b)
    if (!(a > 0 && a < b)) {
      a <- b / 2
    }
    fa <- phi(a)
    for (i in seq_len(64L)) {
      if (fa > 0) {
        break
      }
      b <- a
      fb <- fa
      a <- a / 2
      fa <- phi(a)
    }
    # Every λ tried zeroes the lasso coordinates: λ_max is below them all.
    if (fa <= 0) return(b)
  }
  side <- 0L
  for (i in seq_len(200L)) {
    if (b - a <= 1e-10 * b) {
      return(b)
    }
    mid <- (a * fb - b * fa) / (fb - fa)
    if (!isTRUE(mid > a && mid < b)) {
      mid <- (a + b) / 2
    }
    fc <- h(mid) - mid
    if (fc > 0) {
      a <- mid
      fa <- fc
      if (side == -1L) {
        fb <- fb / 2
      }
      side <- -1L
    } else {
      b <- mid
      fb <- fc
      if (side == 1L) {
        fa <- fa / 2
      }
      side <- 1L
    }
  }
  abort_converge("the search for lambda_max did not converge in 200 steps")
}

# The λ path over grid with warm starts: each λ's fit starts from the last
# one's coefficients and reuses its last quadratic. Returns the deviance,
# objective and coefficients (one column per λ) at each λ.
act_path_fits <- function(ctx, enc, yk, wk, offk, grid) {
  nlambda <- length(grid)
  path_dev <- numeric(nlambda)
  path_obj <- numeric(nlambda)
  path_coef <- matrix(0, enc$k, nlambda)
  beta_w <- rep(0, enc$k)
  for (i in seq_len(nlambda)) {
    res <- act_irls(
      ctx,
      enc,
      yk,
      wk,
      offk,
      grid[i],
      beta_w,
      warm = i > 1L,
      from = if (i > 1L) res
    )
    path_dev[i] <- res$base_dev
    path_obj[i] <- res$dev
    path_coef[, i] <- act_beta_of(ctx, res$beta)
    beta_w <- res$beta
  }
  list(deviance = path_dev, objective = path_obj, coefficients = path_coef)
}

# Grouped cross-validation over grid: k folds of the kept rows by their
# group key, each fitted along the path on its training rows and scored by
# the deviance of its validation rows. Returns the CV table and the λ rule
# chooses.
act_cv <- function(ctx, enc, mapped, yk, wk, offk, group, nfolds, grid, rule) {
  family <- ctx$family
  nlambda <- length(grid)
  folds <- act_folds(group, nfolds)
  # A fold with no kept rows would enter the CV mean and its standard
  # error as a zero deviance, so every one of the k folds must have rows
  # (D39, #70).
  groups <- length(unique(group))
  if (groups < nfolds) {
    abort_data(sprintf(
      paste(
        "k = %d cross-validation folds leave a fold with no rows: the group key has %d",
        "kept groups; use a smaller k"
      ),
      nfolds,
      groups
    ))
  }
  empty <- setdiff(seq_len(nfolds), folds)
  if (length(empty)) {
    abort_data(sprintf(
      paste(
        "cross-validation fold%s %s of k = %d %s no rows: the group key has too few",
        "kept groups for %d folds; use a smaller k"
      ),
      if (length(empty) > 1L) "s" else "",
      paste(empty, collapse = ", "),
      nfolds,
      if (length(empty) > 1L) "have" else "has",
      nfolds
    ))
  }
  dev_mat <- matrix(0, nlambda, nfolds)
  for (f in seq_len(nfolds)) {
    tr <- which(folds != f)
    va <- which(folds == f)
    enc_tr <- act_subset_enc(enc, tr)
    enc_va <- act_subset_enc(enc, va)
    fold <- act_fold_joins(enc, mapped, tr, wk, f)
    beta_f <- rep(0, enc$k)
    for (i in seq_len(nlambda)) {
      res <- act_irls(
        ctx,
        enc_tr,
        yk[tr],
        wk[tr],
        offk[tr],
        grid[i],
        beta_f,
        fold$pinned,
        warm = i > 1L,
        from = if (i > 1L) res
      )
      beta_f <- res$beta
      eta_va <- act_eta(
        enc_va,
        fold$fill(act_beta_of(ctx, res$beta)),
        offk[va],
        include_fixed = TRUE,
        threads = ctx$threads
      )
      dev_mat[i, f] <- sum(family$dev.resids(
        yk[va],
        family$linkinv(eta_va),
        wk[va]
      ))
    }
  }
  cv_mean <- rowMeans(dev_mat)
  cv_se <- apply(dev_mat, 1L, stats::sd) / sqrt(nfolds)
  cv_tab <- data.frame(lambda = grid, deviance = cv_mean, se = cv_se)
  cv_tab$fold <- I(as.data.frame(dev_mat))
  names(cv_tab$fold) <- paste0("fold", seq_len(nfolds))
  imin <- which.min(cv_mean)
  if (rule == "1se") {
    within <- which(cv_mean <= cv_mean[imin] + cv_se[imin])
    chosen <- grid[min(within)] # grid is descending: smallest index = largest λ
  } else {
    chosen <- grid[imin]
  }
  list(table = cv_tab, chosen = chosen)
}

act_engine <- function(
  terms,
  family,
  y,
  data,
  offset,
  weights,
  env,
  lambda,
  max_coef,
  maxit,
  tol,
  inner_maxit,
  inner_tol,
  nlambda = 100L,
  lambda.min.ratio = 0.01,
  group = NULL,
  nfolds = 10L,
  rule = "min",
  start = NULL,
  call = NULL,
  call_env = NULL,
  unit_w_override = NULL,
  threads = 1L,
  batch_size = 4096L,
  scale = TRUE,
  hessian_at_fit = FALSE
) {
  threads <- act_resolve_threads(threads)
  # act_encode() counts the coefficients against max_coef before it builds a
  # spline basis (#114).
  enc <- act_encode(terms, NULL, data, env, offset, weights, max_coef)
  if (enc$k == 0L) {
    abort_data("the formula has no estimable columns")
  }
  act_check_columns(enc)

  keep <- enc$keep
  yk <- y[keep]
  wk <- weights[keep]
  offk <- offset[keep]
  fingerprint <- act_design_fingerprint(enc, yk, wk, offk)
  # The null fit behind the §6.4 weights and λ_max has the fixed terms in its
  # offset, as every fit of the model does (#43).
  offk_null <- offk + enc$fixed_offset

  # §6.4 (D10) standardisation: unit penalty weights from the null fit's
  # IRLS weights, computed once on the full data. A spline keeps its raw
  # B-spline basis, so its bounds and its ridge act on the B-spline
  # coefficients; its standardisation is one scale per term (D30, #57).
  needs_scale <- scale &&
    any(vapply(
      enc$specs,
      function(s) !identical(s$penalty, "none"),
      logical(1)
    ))
  null <- act_null_fit(family, yk, wk, offk_null)
  sc <- if (needs_scale) {
    act_scale_weights(enc, null$w)
  } else {
    list(unit = lapply(seq_along(enc$specs), function(j) rep(1, enc$widths[j])))
  }
  unit_w <- unlist(sc$unit, use.names = FALSE)
  # unit_w_override replaces the unit weights. scale = FALSE sets every one
  # to 1 through it, so each multiplier is λ times the term's weight, the
  # same in every fold (D43, #85); the tests pass a full fit's weights
  # through it to refit one fold's rows as the CV loop fits them (§6.4).
  if (!scale && is.null(unit_w_override)) {
    unit_w_override <- rep(1, enc$k)
  }
  if (!is.null(unit_w_override)) {
    if (length(unit_w_override) != enc$k) {
      abort_data("unit_w_override must have one value per coefficient")
    }
    unit_w <- unit_w_override
  }

  mapped <- act_mapped_terms(enc, !is.numeric(lambda) || lambda > 0)
  M <- if (any(mapped)) act_map_matrix(enc, mapped) else NULL
  pv <- act_penalty_vectors(enc, mapped, unit_w)
  enc$lasso_mask <- pv$lasso_mask
  ctx <- act_irls_context(
    family,
    M,
    pv,
    maxit,
    tol,
    inner_maxit,
    inner_tol,
    threads,
    batch_size
  )

  make_fit <- function(res, lam) {
    beta <- act_beta_of(ctx, res$beta)
    names(beta) <- act_coef_names(terms, enc$structure)
    # The deviance is the model's, at the fit's means; the objective adds
    # twice the penalty, as the line search compares it (#72).
    structure(
      list(
        coefficients = beta,
        deviance = res$base_dev,
        objective = res$dev,
        family = family,
        terms = terms,
        structure = enc$structure,
        widths = enc$widths,
        strides = enc$strides,
        offsets = enc$offsets,
        dropped = enc$dropped,
        nobs = length(yk),
        weight_sum = sum(wk),
        exposure_sum = if (identical(family$link, "log")) {
          sum(exp(offk))
        } else {
          NA_real_
        },
        n_iter = res$it,
        kkt = res$kkt,
        lambda = lam,
        hessian = res$H,
        rhs = res$g,
        quad = res$qu,
        map = M,
        scale = scale,
        scale_weights = unit_w,
        lasso = res$la,
        ridge = res$ri,
        lower = pv$lo,
        upper = pv$hi,
        empty_levels = act_empty_levels(terms, enc$structure),
        control = list(
          maxit = maxit,
          tol = tol,
          inner_maxit = inner_maxit,
          inner_tol = inner_tol,
          max_coef = max_coef
        ),
        path = NULL,
        cv = NULL,
        tweedie = NULL,
        threads = threads,
        batch_size = batch_size,
        fingerprint = fingerprint,
        call = call,
        call_env = call_env
      ),
      class = "act_fit"
    )
  }

  if (is.numeric(lambda)) {
    beta_start <- if (is.null(start)) {
      rep(0, enc$k)
    } else {
      if (length(start) != enc$k) {
        abort_data("start must have one value per coefficient")
      }
      act_beta_in(ctx, start)
    }
    res <- act_irls(
      ctx,
      enc,
      yk,
      wk,
      offk,
      lambda,
      beta_start,
      warm = !is.null(start)
    )
    fit <- make_fit(res, lambda)
    # The stored quadratic is the last IRLS step's, accumulated at that
    # step's start, which the deviance test leaves up to sqrt(tol) from the
    # coefficients. hessian_at_fit (the refit's covariance, #61) adds the
    # Hessian at the coefficients themselves: one more pass over the rows.
    if (hessian_at_fit) {
      y0 <- yk
      w0 <- wk
      if (!is.null(ctx$fam_code)) {
        y0 <- as.double(y0)
        w0 <- as.double(w0)
      }
      fit$hessian_at_fit <- act_irls_quadratic(
        ctx,
        enc,
        y0,
        w0,
        as.double(offk + enc$fixed_offset),
        res$eta,
        res$mu
      )$H
    }
    return(fit)
  }

  # λ path from λ_max down a log grid, warm starts; "cv" adds grouped CV.
  if (lambda == "cv" && is.null(group)) {
    abort_data("lambda = \"cv\" needs a group key")
  }
  lam_max <- act_lambda_max(ctx, enc, yk, wk, offk, null)
  grid <- lam_max * lambda.min.ratio^(seq(0, 1, length.out = nlambda))
  path <- act_path_fits(ctx, enc, yk, wk, offk, grid)
  chosen <- grid[nlambda]
  cv_tab <- NULL
  if (lambda == "cv") {
    cv <- act_cv(
      ctx,
      enc,
      mapped,
      yk,
      wk,
      offk,
      group[keep],
      nfolds,
      grid,
      rule
    )
    cv_tab <- cv$table
    chosen <- cv$chosen
    i0 <- match(chosen, grid)
    res <- act_irls(
      ctx,
      enc,
      yk,
      wk,
      offk,
      chosen,
      act_beta_in(ctx, path$coefficients[, i0]),
      warm = TRUE
    )
  } else {
    res <- act_irls(
      ctx,
      enc,
      yk,
      wk,
      offk,
      grid[nlambda],
      act_beta_in(ctx, path$coefficients[, nlambda]),
      warm = TRUE
    )
  }
  fit <- make_fit(res, chosen)
  path_coef <- path$coefficients
  rownames(path_coef) <- act_coef_names(terms, enc$structure)
  fit$path <- list(
    lambda = grid,
    deviance = path$deviance,
    objective = path$objective,
    coefficients = path_coef
  )
  fit$cv <- cv_tab
  fit
}
