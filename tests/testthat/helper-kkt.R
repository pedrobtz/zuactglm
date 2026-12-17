# The Karush-Kuhn-Tucker oracle of design §9, independent of the fit's
# stored system (#91). From the call's data, response, offset and prior
# weights, the fit's family and its coefficients, it builds the design in
# base R (indicator columns of the fit's levels, splines::splineDesign() on
# its knots, the fixed terms as an offset), the gradient of deviance / 2 from
# the family's own functions, and the §6.4 unit weights from an
# intercept-only glm.fit(). The penalty is the one §6.4 and D30 define,
# written out here: 2 λ weight u |c| for a lasso, λ weight u² c² for a
# ridge, λ weight s² ‖D (0, β)‖² for a spline (D the second differences),
# added to the deviance; fused terms and monotone splines are checked on
# their steps, with the bounds §5.1 gives them. Only the levels, bases,
# knots and cells the fit selected are read from it. A fit that minimises
# another penalty, another bound or another quadratic than the model's fails
# it, as the stored-system check could not see (#88's mutants).

# The design, response and penalty pieces of a fit, rebuilt from its call.
kkt_rebuild <- function(fit) {
  cl <- fit$call
  env <- fit$call_env
  data <- eval(cl$data, env)
  n <- nrow(data)
  fenv <- environment(fit$formula)
  if (is.null(fenv)) fenv <- env
  y <- eval(fit$formula[[2]], data, fenv)
  off <- if (is.null(cl$offset)) rep(0, n) else eval(cl$offset, data, env)
  w <- if (is.null(cl$weights)) rep(1, n) else eval(cl$weights, data, env)
  if (is.matrix(y) && ncol(y) == 2L) { # cbind(successes, failures)
    trials <- y[, 1L] + y[, 2L]
    w <- w * trials
    y <- ifelse(trials == 0, 0, y[, 1L] / trials)
  }
  keep <- is.finite(off) & is.finite(w) & w > 0
  dk <- data[keep, , drop = FALSE]
  value <- function(e) eval(e, dk, fenv)
  key <- function(v) {
    v <- as.character(v)
    v[is.na(v)] <- "(missing)"
    v
  }
  label <- function(e) deparse1(e, collapse = " ")
  X <- list(rep(1, sum(keep)))
  blocks <- list(list(kind = "intercept", cols = 1L, penalty = "none", names = "(Intercept)"))
  fixed <- rep(0, sum(keep))
  add <- function(cols, info) {
    at <- length(X) + seq_along(cols)
    X[at] <<- cols
    info$cols <- at
    blocks[[length(blocks) + 1L]] <<- info
  }
  for (i in seq_along(fit$terms)) {
    tm <- fit$terms[[i]]
    st <- fit$structure[[i]]
    if (tm$kind %in% c("linear", "spline")) {
      x <- value(tm$x)
      lab <- label(tm$x)
      if (identical(st$na, "level"))
        add(list(as.numeric(is.na(x))), list(kind = "linear", penalty = "none",
                                              names = paste0(lab, "(missing)")))
      if (tm$kind == "linear") {
        if (isTRUE(tm$indicator_only)) next # a refit that kept the indicator alone (#58)
        x[is.na(x)] <- 0
        add(list(as.numeric(x)), list(kind = "linear", penalty = tm$penalty, weight = tm$weight,
                                      bound = tm$bound, names = lab))
      } else {
        kn <- st$knots
        lo <- kn[4L]; hi <- kn[length(kn) - 3L]
        x[is.na(x)] <- lo
        B <- splines::splineDesign(kn, pmin(pmax(x, lo), hi), 4L)[, -1L, drop = FALSE]
        add(lapply(seq_len(ncol(B)), function(j) B[, j]),
            list(kind = "spline", penalty = tm$penalty, weight = tm$weight,
                 monotone = tm$monotone, names = paste0(lab, "[", seq_len(ncol(B)), "]")))
      }
    } else if (tm$kind %in% c("nominal", "fused")) {
      raw <- key(value(tm$f))
      if (!is.null(tm$map)) raw <- unname(tm$map[raw]) # a refit's groups (#30, #78)
      lev <- unname(st$join[raw]) # each row's estimated level
      est <- st$levels[unname(st$join[st$levels]) == st$levels]
      nb <- setdiff(est, st$base)
      add(lapply(nb, function(l) as.numeric(lev == l)),
          list(kind = tm$kind, penalty = tm$penalty, weight = tm$weight,
               monotone = if (tm$kind == "fused") tm$monotone else "none",
               levels = est, base = st$base, row_level = lev,
               names = paste0(label(tm$f), " ", nb)))
    } else if (tm$kind == "inter") {
      prefix <- paste0(label(tm$f), ":", label(tm$g), " ")
      nm <- names(fit$coefficients)
      nm <- nm[startsWith(nm, prefix)]
      cell <- paste(key(value(tm$f)), key(value(tm$g)), sep = ":")
      add(lapply(substring(nm, nchar(prefix) + 1L), function(k) as.numeric(cell == k)),
          list(kind = "inter", penalty = tm$penalty, weight = tm$weight, names = nm))
    } else if (tm$kind == "fixed") {
      fixed <- fixed + unname(log(tm$relativities[key(value(tm$f))]))
    }
  }
  X <- do.call(cbind, X)
  list(X = X, y = y[keep], w = w[keep], offset = off[keep] + fixed, blocks = blocks,
       names = unlist(lapply(blocks, `[[`, "names")))
}

# The §6.4 unit weight of each block's solver coordinates (D10, D30): from
# the intercept-only fit's IRLS weights, a linear column's weighted sd, a
# level's or cell's sqrt(π (1 − π)), a fused step's sqrt(π_a + π_b) between
# the level and its neighbour toward the base (the base for (missing)), and
# a spline's root mean of its columns' weighted variances. All 1 with
# scale = FALSE or no penalised term.
kkt_unit_weights <- function(fit, r) {
  blocks <- r$blocks
  unit <- lapply(blocks, function(b) rep(1, length(b$cols)))
  if (!isTRUE(fit$scale) || all(vapply(blocks, function(b) identical(b$penalty, "none"), TRUE)))
    return(unit)
  fam <- fit$family
  g0 <- suppressWarnings(stats::glm.fit(matrix(1, length(r$y), 1L), r$y, weights = r$w,
                                        offset = r$offset, family = fam,
                                        control = list(epsilon = 1e-14, maxit = 200L)))
  eta0 <- g0$linear.predictors
  wn <- r$w * fam$mu.eta(eta0)^2 / fam$variance(fam$linkinv(eta0))
  share <- function(ind) sum(wn[ind]) / sum(wn)
  wvar <- function(v) sum(wn * (v - sum(wn * v) / sum(wn))^2) / sum(wn)
  for (j in seq_along(blocks)) {
    b <- blocks[[j]]
    if (identical(b$penalty, "none")) next
    X <- r$X[, b$cols, drop = FALSE]
    unit[[j]] <- switch(b$kind,
      linear = sqrt(wvar(X[, 1L])),
      nominal = , inter = vapply(seq_along(b$cols), function(c) {
        p <- share(X[, c] == 1); sqrt(p * (1 - p))
      }, 0),
      spline = rep(sqrt(mean(apply(X, 2L, wvar))), length(b$cols)),
      fused = {
        chain <- setdiff(b$levels, "(missing)")
        p <- match(b$base, chain)
        vapply(setdiff(b$levels, b$base), function(l) {
          nbr <- if (l == "(missing)") b$base else chain[match(l, chain) + if (match(l, chain) > p) -1L else 1L]
          sqrt(share(b$row_level == l) + share(b$row_level == nbr))
        }, 0)
      })
  }
  unit
}

# Per solver coordinate: its value c, the gradient s of the smooth part of
# the objective / 2 (deviance / 2 plus the ridges), a scale for s (the sum of
# the absolute per-row terms it adds up), the lasso multiplier m and the
# bounds. The steps of a fused term are δ = β(level) − β(neighbour toward
# the base), so the gradient on δ is the sum over the levels whose path from
# the base crosses that step; a monotone spline's steps are the first
# differences of (0, β), whose gradient is a tail sum.
kkt_system <- function(fit, unit = NULL) {
  r <- kkt_rebuild(fit)
  beta <- unname(fit$coefficients)
  fam <- fit$family
  eta <- as.vector(r$X %*% beta) + r$offset
  mu <- fam$linkinv(eta)
  res <- r$w * (r$y - mu) * fam$mu.eta(eta) / fam$variance(mu)
  g <- -as.vector(crossprod(r$X, res))
  sc <- as.vector(crossprod(abs(r$X), abs(res)))
  if (is.null(unit)) unit <- kkt_unit_weights(fit, r)
  lam <- fit$lambda
  out <- list()
  for (j in seq_along(r$blocks)) {
    b <- r$blocks[[j]]
    cols <- b$cols
    u <- unit[[j]]
    bj <- beta[cols]; gj <- g[cols]; sj <- sc[cols]
    pen <- if (identical(b$penalty, "none") || lam == 0) 0 else lam * b$weight
    m <- rep(0, length(cols)); lo <- rep(-Inf, length(cols)); hi <- rep(Inf, length(cols))
    if (identical(b$penalty, "ridge") && b$kind != "spline") {
      gj <- gj + pen * u^2 * bj
      sj <- sj + abs(pen * u^2 * bj)
    }
    if (identical(b$penalty, "lasso")) m <- pen * u
    if (b$kind == "linear" && identical(b$bound, "positive")) lo <- 0
    if (b$kind == "linear" && identical(b$bound, "negative")) hi <- 0
    cj <- bj
    if (b$kind == "spline") {
      if (pen > 0) {
        D <- diff(diag(length(cols) + 1L), differences = 2L)
        rg <- (pen * u[1L]^2 * crossprod(D) %*% c(0, bj))[-1L]
        gj <- gj + rg; sj <- sj + abs(rg)
      }
      if (b$monotone != "none") {
        cj <- diff(c(0, bj))
        gj <- rev(cumsum(rev(gj))); sj <- rev(cumsum(rev(sj)))
        if (b$monotone == "increasing") lo[] <- 0 else hi[] <- 0
      }
    }
    if (b$kind == "fused") {
      chain <- setdiff(b$levels, "(missing)")
      p <- match(b$base, chain)
      nb <- setdiff(b$levels, b$base)
      coef_of <- function(l) if (l == b$base) 0 else bj[match(l, nb)]
      gd <- sd <- cd <- numeric(length(nb))
      for (q in seq_along(nb)) {
        l <- nb[q]
        if (l == "(missing)") {
          over <- l; nbr <- b$base; below <- NA
        } else {
          i <- match(l, chain)
          below <- i < p
          over <- if (below) chain[seq_len(i)] else chain[i:length(chain)]
          nbr <- chain[i + if (below) 1L else -1L]
        }
        at <- match(over, nb)
        gd[q] <- sum(gj[at]); sd[q] <- sum(sj[at])
        cd[q] <- coef_of(l) - coef_of(nbr)
        if (b$monotone != "none" && !is.na(below)) {
          up <- (b$monotone == "increasing") != below # this step must be >= 0
          if (up) lo[q] <- 0 else hi[q] <- 0
        }
      }
      cj <- cd; gj <- gd; sj <- sd
    }
    out[[j]] <- data.frame(name = b$names, c = cj, s = gj, scale = sj, m = m, lo = lo, hi = hi,
                           stringsAsFactors = FALSE)
  }
  # The size of the data's own terms, X' |w y|, for a fit that prices every
  # row exactly, whose gradient terms all vanish.
  data_size <- max(crossprod(abs(r$X), abs(r$w * r$y)))
  list(table = do.call(rbind, out), names = r$names, unit = unit, data_size = data_size)
}

# The KKT violation of each solver coordinate: the distance from 0 to the
# subdifferential s + m ∂|c| plus the normal cone of the bounds at c, a
# coordinate within ztol of 0 or of a bound being at it, and Inf for one
# outside its bounds.
kkt_violation <- function(tab, ztol) {
  zero <- abs(tab$c) <= ztol
  a <- ifelse(zero, tab$s - tab$m, tab$s + tab$m * sign(tab$c))
  b <- ifelse(zero, tab$s + tab$m, a)
  at_lo <- is.finite(tab$lo) & tab$c <= tab$lo + ztol
  at_hi <- is.finite(tab$hi) & tab$c >= tab$hi - ztol
  viol <- ifelse(at_lo & at_hi, 0,
                 ifelse(at_lo, pmax(0, -b), ifelse(at_hi, pmax(0, a), pmax(0, a, -b))))
  viol[tab$c < tab$lo - ztol | tab$c > tab$hi + ztol] <- Inf
  viol
}

# The oracle's measures of a fit: whether the rebuilt columns are the fit's,
# the largest difference of the recomputed §6.4 unit weights from the fit's
# (relative), and the largest KKT violation relative to the size of the
# gradient's terms and the lasso multiplier, with where it is. unit
# overrides the unit weights, for an engine fit given unit_w_override.
kkt_check <- function(fit, unit = NULL) {
  sys <- kkt_system(fit, unit)
  tab <- sys$table
  ztol <- 1e-10 * (1 + max(abs(fit$coefficients)))
  viol <- kkt_violation(tab, ztol)
  # A coordinate whose gradient terms all but cancel, a level the fit
  # prices exactly, is measured against the largest coordinate's terms, and
  # a fit that prices every row exactly against the data's.
  size <- tab$scale + tab$m
  rel <- viol / pmax(size, 1e-4 * max(size), 1e-8 * sys$data_size, 1e-300)
  u <- unname(unlist(sys$unit))
  worst <- which.max(rel)
  list(names_ok = identical(sys$names, names(fit$coefficients)),
       unit_diff = if (is.null(unit)) max(abs(u - unname(fit$scale_weights)) / u) else 0,
       rel = max(rel), at = tab$name[worst], abs = viol[worst])
}

# The solver's own KKT residual of the inner system the fit stores (its
# Hessian, spline quadratic, right-hand side, penalties and bounds), at the
# fit's coefficients in the solver's coordinates, per coordinate. Each is in
# gradient units, which grow with a column's scale, so it is measured as the
# inner solver measures a step (D26): times s_j = min(1, sqrt(H_11 / H_jj)),
# the coefficient that moves the linear predictor by one in curvature-
# weighted root mean square relative to the intercept's, 1 where H_jj is not
# above H_11 (#129). A covariate multiplied by 1e4 has its residual divided
# by 1e4; an indicator, step or spline column is held to the absolute
# residual. Returns the largest measured residual, the largest absolute one
# and the smallest s_j.
kkt_stored <- function(fit) {
  H <- fit$hessian
  if (!is.null(fit$quad)) H <- H + fit$quad
  b <- unname(fit$coefficients)
  c <- if (is.null(fit$map)) b else as.vector(solve(fit$map, b))
  s <- as.vector(H %*% c) - fit$rhs + fit$ridge * c
  tab <- data.frame(c = c, s = s, m = fit$lasso, lo = fit$lower, hi = fit$upper)
  v <- kkt_violation(tab, 1e-10 * (1 + max(abs(c))))
  h <- diag(H)
  sj <- ifelse(h > h[1L] & h > 0, sqrt(h[1L] / h), 1)
  list(rel = max(v * sj), abs = max(v), at = names(fit$coefficients)[which.max(v * sj)],
       s_min = min(sj))
}

# The oracle: the coordinates' names and §6.4 unit weights are the fit's,
# each violation is at most tol, and the solver's own residual, measured by
# kkt_stored(), is at most tol_stored; the largest residual the solver
# reports is then at most tol_stored / s_min, which is tol_stored for a fit
# with no column scaled above the intercept's curvature.
expect_kkt <- function(fit, tol = 1e-6, tol_stored = 1e-8, unit = NULL) {
  k <- kkt_check(fit, unit)
  expect_true(k$names_ok, label = "the rebuilt design's columns are the fit's")
  expect_true(k$unit_diff <= 1e-6,
              label = sprintf("the §6.4 unit weights recomputed from glm.fit() (rel diff %.3g)",
                              k$unit_diff))
  expect_true(k$rel <= tol, label = sprintf("kkt from the data (max rel viol %.3g at %s, abs %.3g)",
                                            k$rel, k$at, k$abs))
  st <- kkt_stored(fit)
  expect_true(st$rel <= tol_stored,
              label = sprintf("kkt of the stored system (%.3g at %s, abs %.3g, fit$kkt %.3g)",
                              st$rel, st$at, st$abs, fit$kkt))
  expect_true(fit$kkt <= tol_stored / st$s_min,
              label = sprintf("kkt stored in fit (%.3g, bound %.3g)", fit$kkt,
                              tol_stored / st$s_min))
  invisible(k$rel)
}

# The package's act_fit(), before setup-kkt.R replaces it for the test run.
act_fit_unchecked <- zuactglm::act_fit

# Every act_fit() of the tests goes through the oracle: setup-kkt.R binds
# act_fit to this for the whole run, which makes the fit with the package's
# act_fit() in the caller's frame, as if called directly, and checks it
# before returning it. A fit from a batch source is not checked, as reading
# the source again would change what a test counts; D7 makes it the
# in-memory fit, which is. The option zuactglm.test_kkt = FALSE turns the
# check off, for a fit meant not to have converged.
checked_act_fit <- function(...) {
  cl <- sys.call()
  cl[[1L]] <- quote(act_fit_unchecked)
  fit <- eval(cl, parent.frame())
  if (!isFALSE(getOption("zuactglm.test_kkt")) && !is.function(eval(fit$call$data, fit$call_env)))
    expect_kkt(fit)
  fit
}
