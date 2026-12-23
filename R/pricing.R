# Pricing outputs (relativities, lift, Gini, compare) and the tariff export
# (§5.3, §6.8, D15).

# The environment the fit's call is evaluated in: never the training data,
# which may be gone by the time a holdout is scored (#29).
act_call_env <- function(fit) {
  if (is.null(fit$call_env)) globalenv() else fit$call_env
}

# A relativity is exp(coef), the same at every level of the other terms and
# every offset, under a log link only: under another link
# linkinv(intercept + coef) / linkinv(intercept) moves with them, and its
# delta-method interval can be reversed. So act_relativities(),
# act_compare() and predict(type = "relativity") refuse it, as act_tariff()
# does (D22, #104).
act_need_log_link <- function(fit, what) {
  if (!identical(fit$family$link, "log")) {
    abort_data(
      sprintf(
        paste(
          "%s needs a log link, not %s, as a relativity is exp(coefficient) only",
          "under it; act_refit() gives the link-scale Wald coefficients, se and vcov"
        ),
        what,
        fit$family$link
      ),
      link = fit$family$link
    )
  }
}

# Variable name of term i of a fit.
act_term_var <- function(fit, i) {
  tm <- fit$terms[[i]]
  act_term_label(
    if (tm$kind %in% c("nominal", "fused", "inter", "fixed")) tm$f else tm$x
  )
}

#' Relativities per level of a factor term
#'
#' The published relativities come from the unpenalised refit on the selected
#' structure, not from the shrunken penalised fit, so `relativity` is `exp()`
#' of the refit coefficient against
#' the base level. A relativity needs a log link: under any other link
#' `linkinv(intercept + coef) / linkinv(intercept)` changes with the other
#' terms' levels and the offset, so it is not a relativity, and its
#' delta-method interval can be reversed. A fit with another link is refused
#' with `zuactglm_error_data`, as [act_tariff()] refuses it; [act_refit()]
#' gives its link-scale Wald coefficients, `se` and `vcov`.
#' `interval = "refit"`, the
#' only value this version offers, gives Wald intervals from the refit's standard
#' errors, conditional on the selected structure. Levels merged with the
#' base carry `merged_with_base = TRUE` and `NA` intervals — a flag, not a
#' zero-width interval. A level with no rows in the fit has `empty = TRUE`
#' and the relativity of the level it joined (see [act_fit()]): an empty
#' nominal level is merged with the base.
#'
#' The `fit` of an [act_refit()] estimates its collapsed terms on groups;
#' its table still has a row per raw level, with the fit's base and empty
#' levels, so it is the table of the fit it was refitted from.
#'
#' @inheritParams act_groups
#' @param term name or index of a [t_nominal()] or [t_fused()] term of the
#'   fit. The name is the term's expression as one line of text (as in the
#'   coefficient names), matched among the fit's nominal and fused terms
#'   only, so an interaction of the same variable does not hide it.
#' @param interval `"refit"`, the only value this version offers: Wald
#'   intervals from the refit.
#' @return A data frame with one row per level: `variable`, `level`,
#'   `relativity`, `se`, `lower`, `upper`, `group`, `base`,
#'   `merged_with_base`, `empty`.
#' @examples
#' fit <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20)
#' act_relativities(fit, "region")
#' @family pricing
#' @export
act_relativities <- function(fit, term, interval = "refit") {
  if (!identical(interval, "refit")) {
    abort_data("interval must be \"refit\", the only value this version offers")
  }
  act_check_fit(fit, "act_relativities()")
  act_need_log_link(fit, "act_relativities()")
  vars <- vapply(
    seq_along(fit$terms),
    function(i) act_term_var(fit, i),
    character(1)
  )
  if (is.character(term) && length(term) == 1L) {
    # A name is matched among the factor terms only, so an interaction of
    # the same variable ahead of it does not hide it (#76).
    levelled <- which(vapply(
      fit$terms,
      function(tm) tm$kind %in% c("nominal", "fused"),
      logical(1)
    ))
    i <- levelled[match(term, vars[levelled])]
    if (is.na(i)) {
      if (term %in% vars) {
        abort_data(
          "act_relativities() is per level of a t_nominal() or t_fused() term"
        )
      }
      abort_data(sprintf("the fit has no term named \"%s\"", term))
    }
  } else if (
    is.numeric(term) &&
      length(term) == 1L &&
      term == trunc(term) &&
      term >= 1 &&
      term <= length(fit$terms)
  ) {
    i <- as.integer(term)
  } else {
    abort_data("term must be a term name or a term index")
  }
  if (!fit$terms[[i]]$kind %in% c("nominal", "fused")) {
    abort_data(
      "act_relativities() is per level of a t_nominal() or t_fused() term"
    )
  }
  act_relativities_of(fit, i, act_refit(fit))
}

# The relativity table of factor term i of a fit, from its refit rf: one
# refit serves every table of act_tariff() and act_compare(), so a streamed
# source is read once per call and every table comes from the same refit
# (#101).
act_relativities_of <- function(fit, i, rf) {
  tm <- fit$terms[[i]]
  st <- fit$structure[[i]]
  var <- act_term_var(fit, i)
  join <- act_join(st)
  own_empty <- st$levels[unname(join) != st$levels] # priced as the level they joined (#36)
  # A refit's term is estimated on groups, and its map takes each raw level
  # to one: the table has a row per raw level, with the raw base and the raw
  # levels that had no rows, as the fit's own table (#79). at is each row's
  # level in the term's structure.
  map <- if (is.null(tm$map)) stats::setNames(st$levels, st$levels) else tm$map
  lvls <- names(map)
  base <- if (is.null(tm$map)) st$base else tm$raw_base
  empty <- if (is.null(tm$map)) own_empty else tm$raw_empty
  at <- match(unname(map), st$levels)
  b0 <- rf$coefficients[["(Intercept)"]]
  base_rate <- fit$family$linkinv(b0)
  # The merged group of each level, aligned with `lvls` by name (#25), and
  # the label the refit names its coefficient by: a fused term's group
  # label, a nominal level's own name or the base's.
  if (tm$kind == "fused") {
    g <- act_term_groups(tm, st, fit$coefficients)
    grp <- g$group[at]
    rf_lab <- act_fused_group_labels(g)[at]
  } else {
    # A level the lasso set to zero is merged with the base, as in act_refit(),
    # and so is an empty level.
    pen <- !identical(tm$penalty, "none")
    nz <- vapply(
      st$levels,
      function(lv) {
        lv == st$base ||
          (!lv %in% own_empty &&
            (!pen ||
              abs(fit$coefficients[[paste0(var, " ", lv)]]) > act_zero_tol))
      },
      logical(1)
    )
    if (!any(nz[st$levels != st$base])) {
      nz[] <- FALSE
    } # whole term dropped
    rf_lab <- ifelse(nz, st$levels, st$base)[at]
    grp <- match(rf_lab, unique(rf_lab))
  }
  base_grp <- grp[lvls == base]
  rf_name <- paste0(var, " ", rf_lab)
  merged <- grp == base_grp
  if (any(!merged & !rf_name %in% names(rf$coefficients))) {
    abort_data(sprintf("the refit has no coefficient for a level of %s", var))
  }
  coef <- ifelse(merged, 0, unname(rf$coefficients[rf_name]))
  se <- ifelse(merged, 0, unname(rf$se[rf_name]))
  eta_l <- b0 + coef
  rel <- fit$family$linkinv(eta_l) / base_rate
  se_rel <- fit$family$mu.eta(eta_l) * se / base_rate
  z <- stats::qnorm(0.975)
  lower <- fit$family$linkinv(b0 + coef - z * se) / base_rate
  upper <- fit$family$linkinv(b0 + coef + z * se) / base_rate
  merged_with_base <- merged & lvls != base
  # the base and levels merged with it are flagged, not given [1, 1]
  lower[merged] <- NA_real_
  upper[merged] <- NA_real_
  data.frame(
    variable = var,
    level = lvls,
    relativity = rel,
    se = se_rel,
    lower = lower,
    upper = upper,
    group = grp,
    base = lvls == base,
    merged_with_base = merged_with_base,
    empty = lvls %in% empty,
    stringsAsFactors = FALSE
  )
}

# What lift and Gini need from data (#29): the predicted rate per unit of
# exposure (predict(type = "response"), the offset left out), the expected
# count with the fit's offset evaluated on data, the observed response and
# the exposure. Exposure is the caller's, or exp(offset) for a log link with
# an offset, or 1 per row; the fit's weights are never exposure. A row's
# observed response is its total, the successes of a cbind() response,
# whose expected total is the trials times the expected proportion (#59).
act_holdout <- function(fit, data, exposure) {
  n <- nrow(data)
  env <- act_call_env(fit)
  eta <- stats::predict(fit, data, type = "link")
  off <- act_offset(fit$call$offset, data, env, n) # never recycled (#73)
  # The response is finite, but a holdout is scored, not fitted, so the
  # family's domain is not checked (#83).
  resp <- act_response(
    act_eval(
      fit$formula[[2]],
      data,
      act_formula_env(fit$formula, env),
      "the response"
    ),
    rep(1, n),
    fit$family,
    domain = FALSE
  )
  y <- as.numeric(resp$total)
  if (is.null(exposure)) {
    exposure <- if (
      identical(fit$family$link, "log") && !is.null(fit$call$offset)
    ) {
      exp(off)
    } else {
      rep(1, n)
    }
  }
  if (
    !is.numeric(exposure) ||
      length(exposure) != n ||
      any(!is.finite(exposure)) ||
      any(exposure < 0) ||
      !(sum(exposure) > 0)
  ) {
    abort_data(
      "exposure must be finite, non-negative, one value per row, with a positive total"
    )
  }
  list(
    rate = fit$family$linkinv(eta),
    expected = resp$trials * fit$family$linkinv(eta + off),
    y = y,
    exposure = as.numeric(exposure)
  )
}

# Evaluates a caller's exposure argument in data, then the caller's frame.
act_exposure_arg <- function(expr, data, env) {
  if (is.null(expr)) NULL else act_eval(expr, data, env, "the exposure")
}

#' Lift and double-lift tables
#'
#' Rows of `data` are sorted by predicted rate (`predict(type =
#' "response")`, per unit of exposure), largest first, and split into `g`
#' groups of near-equal row counts: row i of n falls in group
#' `ceiling(i * g / n)`. Rows with the same predicted rate are never split,
#' as in [act_gini()]: a block of tied rows goes wholly to the group of its
#' middle row, so the table does not depend on the order of the rows. Ties
#' make the groups unequal, and a group with no rows (more groups than a
#' factor-only model has distinct rates, say) has zero counts and an `NA`
#' lift. The lift of a group is its observed claim rate,
#' observed response over exposure, divided by the overall rate. The double
#' lift crosses those groups with the levels of the first factor term of the
#' fit.
#'
#' Exposure is `exposure` when given. Otherwise it is `exp(offset)` for a
#' log-link fit with an offset (the usual `offset = log(exposure)`), and 1
#' per row for any other fit. The fit's weights are not exposure. The
#' response is taken as each row's total (a claim count or amount), and
#' `predicted` is the expected total, offset included. For a binomial
#' response `cbind(successes, failures)` that total is the successes and
#' `predicted` the trials times the predicted probability; pass
#' `exposure = successes + failures` for rates per trial.
#'
#' @inheritParams act_groups
#' @param data data frame scored with [predict.act_fit()]; the response and
#'   offset are taken from the fit's call and evaluated in `data`, and an
#'   offset that does not give one number per row is refused, never recycled.
#' @param g number of groups (>= 2, <= nrow(data)).
#' @param exposure optional exposure per row, evaluated in `data` like
#'   [act_fit()]'s `offset`: finite, non-negative, with a positive total.
#' @return A list: `lift`, a data frame with `group`, `n`, `exposure`,
#'   `observed`, `predicted` and `lift`; and `double_lift`, a `g` x levels
#'   matrix of cell lifts (`NA` where a cell has no exposure).
#' @examples
#' train <- policies[policies$policy_id %% 5 != 0, ]
#' test <- policies[policies$policy_id %% 5 == 0, ]
#' fit <- act_fit(claims ~ t_fused(driver_age) + t_nominal(region),
#'   family = poisson(), offset = log(exposure), data = train)
#' act_lift(fit, test, g = 5)$lift
#' @family pricing
#' @export
act_lift <- function(fit, data, g = 10L, exposure = NULL) {
  act_check_fit(fit, "act_lift()")
  if (!is.data.frame(data)) {
    abort_data("data must be a data frame")
  }
  n <- nrow(data)
  if (
    !is.numeric(g) ||
      length(g) != 1L ||
      !is.finite(g) ||
      g != trunc(g) ||
      g < 2 ||
      g > n
  ) {
    abort_data("g must be one integer in 2..nrow(data)")
  }
  g <- as.integer(g)
  h <- act_holdout(
    fit,
    data,
    act_exposure_arg(substitute(exposure), data, parent.frame())
  )
  # Rows ranked by rate, largest first; ties are broken by the summed values,
  # so rows still tied are interchangeable and no sum below depends on the
  # data's row order (§9, #81).
  o <- order(h$rate, h$exposure, h$y, h$expected, decreasing = TRUE)
  rate <- h$rate[o]
  y <- h$y[o]
  e <- h$exposure[o]
  expected <- h$expected[o]
  # Row i of n falls in group ceiling(i g / n), and a block of tied rates goes
  # wholly to the group of its middle row, so a group can be empty (#81).
  start <- which(c(TRUE, rate[-1L] != rate[-n]))
  end <- c(start[-1L] - 1L, n)
  mid <- ceiling((start + end) / 2)
  grp <- rep(ceiling(mid * g / n), end - start + 1L)
  by_group <- function(v) {
    s <- numeric(g)
    r <- rowsum(v, grp)
    s[as.integer(rownames(r))] <- r[, 1L]
    s
  }
  overall <- sum(y) / sum(e)
  lift <- data.frame(
    group = seq_len(g),
    n = as.integer(tabulate(grp, nbins = g)),
    exposure = by_group(e),
    observed = by_group(y),
    predicted = by_group(expected)
  )
  lift$lift <- ifelse(
    lift$exposure > 0,
    (lift$observed / lift$exposure) / overall,
    NA_real_
  )
  # double lift: group x level of the first factor term
  fterm <- NULL
  for (i in seq_along(fit$terms)) {
    if (fit$terms[[i]]$kind %in% c("nominal", "fused")) {
      fterm <- i
      break
    }
  }
  double_lift <- NULL
  if (!is.null(fterm)) {
    f <- act_term_factor(
      fit$terms[[fterm]],
      data,
      act_formula_env(fit$formula, act_call_env(fit)),
      "a factor term"
    )[o]
    levs <- fit$structure[[fterm]]$levels
    double_lift <- matrix(
      NA_real_,
      g,
      length(levs),
      dimnames = list(NULL, levs)
    )
    # One pass over the rows: each row's cell of the g x levels matrix, its
    # exposure and response summed by cell in row order (#110).
    lv <- match(as.character(f), levs)
    ok <- !is.na(lv)
    cell <- grp[ok] + g * (lv[ok] - 1L)
    sums <- rowsum(cbind(e[ok], y[ok]), cell, reorder = TRUE)
    at <- as.integer(rownames(sums))
    has <- sums[, 1L] > 0
    double_lift[at[has]] <- (sums[has, 2L] / sums[has, 1L]) / overall
  }
  list(lift = lift, double_lift = double_lift)
}

#' Gini index of the predictions on data
#'
#' The ordered Lorenz Gini: rows are sorted by predicted rate, lowest first,
#' and the cumulative share of observed losses (the response) is set
#' against the cumulative share of exposure. The Gini is twice the area
#' between the line of equality and that curve. It is 0 for a model that
#' ranks no better than chance, positive when it ranks the risks that turn
#' out costlier higher, and negative when it ranks them the wrong way. Rows
#' tied on the prediction count as one block. Exposure is as in
#' [act_lift()].
#'
#' @inheritParams act_lift
#' @return The Gini index, a single number in (-1, 1).
#' @examples
#' train <- policies[policies$policy_id %% 5 != 0, ]
#' test <- policies[policies$policy_id %% 5 == 0, ]
#' fit <- act_fit(claims ~ t_fused(driver_age) + t_nominal(region),
#'   family = poisson(), offset = log(exposure), data = train)
#' act_gini(fit, test)
#' @family pricing
#' @export
act_gini <- function(fit, data, exposure = NULL) {
  act_check_fit(fit, "act_gini()")
  if (!is.data.frame(data) || !nrow(data)) {
    abort_data("data must be a data frame with rows")
  }
  act_gini_of(act_holdout(
    fit,
    data,
    act_exposure_arg(substitute(exposure), data, parent.frame())
  ))
}

# The ordered Lorenz Gini in O(n log n) (#29): rows sorted by rate, tied
# rates merged into one block, then 1 - 2 x the trapezoid area under the
# block ends' (exposure share, loss share) points.
act_gini_of <- function(h) {
  if (!(sum(h$y) > 0)) {
    abort_data("the observed losses must have a positive total")
  }
  # Ties broken by the summed values, so no sum depends on the row order (#81).
  o <- order(h$rate, h$exposure, h$y)
  rate <- h$rate[o]
  e <- h$exposure[o]
  y <- h$y[o]
  blk <- cumsum(c(TRUE, diff(rate) != 0))
  x <- c(0, cumsum(as.numeric(rowsum(e, blk)))) / sum(e)
  l <- c(0, cumsum(as.numeric(rowsum(y, blk)))) / sum(y)
  m <- length(x)
  1 - sum((x[-1] - x[-m]) * (l[-1] + l[-m]))
}

#' Compare two model versions
#'
#' Per level of every factor term the two fits share, the relativity under
#' each model and a status: `"unchanged"` when they agree, `"moved"`
#' otherwise. Identical models report no change. A shared term whose two
#' tables have no level in common has no rows.
#'
#' The relativities are the published ones, from each fit's unpenalised
#' refit ([act_relativities()]), so both fits need a log link: a fit with
#' another is refused with `zuactglm_error_data`. The new fit's are put on the old fit's base:
#' divided by the new relativity of the old base level, when the new table
#' has that level, so two fits that price alike on different bases report
#' no change. The Ginis are those of the fits as given, scored by [predict()]
#' as [act_gini()] scores them, both on one exposure: `exposure` when given,
#' else the old fit's default (see [act_lift()]), so the pair differs only
#' by the fits' rankings.
#'
#' @param old,new [act_fit()] objects.
#' @param data data frame both are scored on for the Gini comparison.
#' @param exposure optional exposure per row, as in [act_lift()], used for
#'   both Ginis.
#' @return A list: `changes`, a data frame with `variable`, `level`, `old`,
#'   `new` (on the old base), `ratio` and `status`; and `gini`, the named
#'   pair of [act_gini()] values on `data` at the one exposure.
#' @examples
#' old <- act_fit(claims ~ t_nominal(region), family = poisson(),
#'   offset = log(exposure), data = policies)
#' new <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20)
#' act_compare(old, new, policies)
#' @family pricing
#' @export
act_compare <- function(old, new, data, exposure = NULL) {
  act_check_fit(old, "act_compare()", "act_fit objects")
  act_check_fit(new, "act_compare()", "act_fit objects")
  act_need_log_link(old, "act_compare()")
  act_need_log_link(new, "act_compare()")
  if (!is.data.frame(data) || !nrow(data)) {
    abort_data("data must be a data frame with rows")
  }
  e <- act_exposure_arg(substitute(exposure), data, parent.frame())
  vars_old <- vapply(
    seq_along(old$terms),
    function(i) act_term_var(old, i),
    character(1)
  )
  vars_new <- vapply(
    seq_along(new$terms),
    function(i) act_term_var(new, i),
    character(1)
  )
  factor_old <- which(vapply(
    old$terms,
    function(tm) tm$kind %in% c("nominal", "fused"),
    logical(1)
  ))
  factor_new <- which(vapply(
    new$terms,
    function(tm) tm$kind %in% c("nominal", "fused"),
    logical(1)
  ))
  shared <- intersect(vars_old[factor_old], vars_new[factor_new])
  rows <- list()
  # One refit per fit, whatever the number of shared terms (#101).
  rf_old <- if (length(shared)) act_refit(old)
  rf_new <- if (length(shared)) act_refit(new)
  for (v in shared) {
    r1 <- act_relativities_of(
      old,
      factor_old[match(v, vars_old[factor_old])],
      rf_old
    )
    r2 <- act_relativities_of(
      new,
      factor_new[match(v, vars_new[factor_new])],
      rf_new
    )
    lv <- intersect(r1$level, r2$level)
    if (!length(lv)) {
      next
    } # no level in common: the term has no rows (#84)
    o <- r1$relativity[match(lv, r1$level)]
    # The new table on the old fit's base, so two fits that price alike on
    # other bases agree level by level (#112).
    b_old <- r1$level[r1$base]
    rebase <- if (b_old %in% r2$level) r2$relativity[r2$level == b_old] else 1
    nw <- (r2$relativity / rebase)[match(lv, r2$level)]
    status <- ifelse(
      abs(nw - o) <= act_zero_tol * pmax(1, abs(o)),
      "unchanged",
      "moved"
    )
    rows[[v]] <- data.frame(
      variable = v,
      level = lv,
      old = o,
      new = nw,
      ratio = nw / o,
      status = status,
      stringsAsFactors = FALSE
    )
  }
  changes <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(
      variable = character(0),
      level = character(0),
      old = numeric(0),
      new = numeric(0),
      ratio = numeric(0),
      status = character(0)
    )
  }
  # One exposure for both Ginis: the caller's, else the old fit's default,
  # so the pair differs only by the models' rankings (#112).
  h_old <- act_holdout(old, data, e)
  h_new <- act_holdout(new, data, if (is.null(e)) h_old$exposure else e)
  list(
    changes = changes,
    gini = c(old = act_gini_of(h_old), new = act_gini_of(h_new))
  )
}

# FNV-1a-64 of a raw vector, exact in doubles: the state is four 16-bit
# limbs (least significant first), so no product exceeds 2^34 and every step
# is exact (#28). Returns 16 lower-case hex digits.
act_fnv1a64 <- function(bytes) {
  h <- c(0x2325, 0x8422, 0x9ce4, 0xcbf2) # offset basis cbf29ce484222325
  p <- c(0x01b3, 0x0000, 0x0100, 0x0000) # prime 2^40 + 0x1b3
  for (b in as.integer(bytes)) {
    h[1] <- bitwXor(as.integer(h[1]), b)
    r <- c(
      h[1] * p[1],
      h[1] * p[2] + h[2] * p[1],
      h[1] * p[3] + h[2] * p[2] + h[3] * p[1],
      h[1] * p[4] + h[2] * p[3] + h[3] * p[2] + h[4] * p[1]
    )
    carry <- 0
    for (i in 1:4) {
      v <- r[i] + carry
      h[i] <- v %% 65536
      carry <- v %/% 65536
    }
  }
  paste(sprintf("%04x", as.integer(rev(h))), collapse = "")
}

# The tariff's coefficient hash: FNV-1a-64 over the little-endian IEEE-754
# bytes of the exported coefficients, in order (D22).
act_coef_hash <- function(coef) {
  act_fnv1a64(writeBin(as.numeric(coef), raw(), size = 8L, endian = "little"))
}

# The "%.17g" text of each double: 17 significant digits, which a correctly
# rounded parser reads back as the same double. Written by C's snprintf(),
# since R's sprintf() gets the last digits wrong on Windows arm64 (#141).
# Non-finite values read as R's sprintf() writes them.
act_format17 <- function(x) {
  x <- as.double(x)
  out <- .Call(C_zag_format17, x)
  out[is.nan(x)] <- "NaN"
  out[is.na(x) & !is.nan(x)] <- "NA"
  out[!is.na(x) & x == Inf] <- "Inf"
  out[!is.na(x) & x == -Inf] <- "-Inf"
  out
}

# Minimal JSON serialiser for the tariff document: named lists are objects
# (an empty one with a names attribute, act_json_object(), too), unnamed
# lists and data frames are arrays (a data frame as an array of row
# objects), atomic vectors are scalars or arrays, NA/NULL become null.
act_json_str <- function(s) {
  s <- enc2utf8(s)
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  # every control character U+0001..U+001F (R strings hold no NUL), #27
  short <- c("8" = "\\b", "9" = "\\t", "10" = "\\n", "12" = "\\f", "13" = "\\r")
  for (k in 1:31) {
    esc <- if (as.character(k) %in% names(short)) {
      short[[as.character(k)]]
    } else {
      sprintf("\\u%04x", k)
    }
    s <- gsub(intToUtf8(k), esc, s, fixed = TRUE)
  }
  paste0("\"", s, "\"")
}
act_json_object <- function(x) {
  if (is.null(names(x))) {
    names(x) <- character(length(x))
  }
  x
}
act_json_serialize <- function(x) {
  if (is.null(x)) {
    return("null")
  }
  if (is.data.frame(x)) {
    # a data frame serialises as an array of row objects, one field per column
    rows <- lapply(seq_len(nrow(x)), function(i) {
      act_json_serialize(stats::setNames(
        lapply(names(x), function(nm) x[[nm]][i]),
        names(x)
      ))
    })
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }
  if (is.list(x)) {
    # A named list is an object, an empty one too, so a field keyed by term
    # has one JSON type whether or not the tariff has terms (#111).
    if (!is.null(names(x)) && !length(x)) {
      return("{}")
    }
    if (!is.null(names(x)) && all(nzchar(names(x)))) {
      return(paste0(
        "{",
        paste(
          paste0(
            act_json_str(names(x)),
            ":",
            vapply(x, act_json_serialize, character(1))
          ),
          collapse = ","
        ),
        "}"
      ))
    }
    return(paste0(
      "[",
      paste(vapply(x, act_json_serialize, character(1)), collapse = ","),
      "]"
    ))
  }
  if (length(x) == 0L) {
    return("[]")
  }
  if (length(x) > 1L) {
    return(paste0(
      "[",
      paste(
        vapply(x, function(e) act_json_serialize(e), character(1)),
        collapse = ","
      ),
      "]"
    ))
  }
  if (is.logical(x)) {
    return(
      if (is.na(x)) {
        "null"
      } else if (x) {
        "true"
      } else {
        "false"
      }
    )
  }
  if (is.numeric(x)) {
    return(if (!is.finite(x)) "null" else act_format17(x))
  }
  if (is.character(x)) {
    return(if (is.na(x)) "null" else act_json_str(x))
  }
  stop("act_json_serialize: unsupported type")
}

# CSV writer with %.17g numbers: a correctly rounded parser gives the doubles
# back hex-exact. R's read.csv does so only where long double has a 64-bit
# mantissa (#12, D22).
act_write_csv <- function(df, file) {
  cols <- lapply(df, function(col) {
    if (is.numeric(col)) {
      out <- act_format17(col)
      out[is.na(col)] <- "NA"
      out
    } else if (is.logical(col)) {
      out <- ifelse(is.na(col), "NA", ifelse(col, "TRUE", "FALSE"))
      out
    } else {
      out <- enc2utf8(as.character(col))
      out[is.na(out)] <- "NA"
      paste0("\"", gsub("\"", "\"\"", out, fixed = TRUE), "\"")
    }
  })
  writeLines(
    enc2utf8(c(
      paste(names(df), collapse = ","),
      do.call(paste, c(cols, sep = ","))
    )),
    file,
    useBytes = TRUE
  )
}

# The file name of the table of term k, labelled label (#62, D45):
# tariff_<k>_<label>.csv, with every byte of the label outside [A-Za-z0-9_.-]
# replaced by "_" and the label cut to 32 bytes. k is unique per term and
# ends at the first "_", so the names are unique even ignoring case, and
# the bytes are taken as R holds them, so the name is the same in any
# locale. The "tariff_" prefix keeps every stem off Windows' device names.
act_tariff_file_rule <- paste(
  "tariff_<k>_<label>.csv: k the term's position in the formula, label the term's",
  "expression with every byte outside A-Za-z0-9_.- replaced by _ and cut to 32 bytes"
)
act_tariff_file <- function(k, label) {
  b <- charToRaw(label)
  b[
    !b %in%
      charToRaw(paste0(
        paste(LETTERS, collapse = ""),
        paste(letters, collapse = ""),
        "0123456789_.-"
      ))
  ] <- charToRaw("_")
  paste0(
    "tariff_",
    sprintf("%d", as.integer(k)),
    "_",
    rawToChar(b[seq_len(min(length(b), 32L))]),
    ".csv"
  )
}

# What is at a tariff's path (#80, D46): "absent", "empty" (a directory with
# no entries) or "tariff" (a previous export: a tariff.json that zuactglm
# wrote, a base_rate.csv and tables named by D45's rule, nothing else, every
# one a file). Anything else is refused.
act_tariff_target <- function(path) {
  if (!file.exists(path)) {
    return("absent")
  }
  if (!dir.exists(path)) {
    abort_data(sprintf("path %s exists and is not a directory", path))
  }
  entries <- list.files(path, all.files = TRUE, no.. = TRUE)
  if (!length(entries)) {
    return("empty")
  }
  json <- file.path(path, "tariff.json")
  head <- charToRaw("{\"package\":\"zuactglm\"")
  is_tariff <- all(c("tariff.json", "base_rate.csv") %in% entries) &&
    all(
      entries %in%
        c("tariff.json", "base_rate.csv") |
        grepl("^tariff_[0-9]+_[A-Za-z0-9_.-]+[.]csv$", entries)
    ) &&
    !any(dir.exists(file.path(path, entries))) &&
    identical(readBin(json, "raw", length(head)), head)
  if (!is_tariff) {
    abort_data(sprintf(
      paste(
        "directory %s is not empty and not a tariff; act_tariff() replaces",
        "only a previous tariff, so give a new or empty directory"
      ),
      path
    ))
  }
  "tariff"
}

# Writes a tariff by write(dir) into a new directory beside path, then
# renames it to path: a previous tariff or an empty directory there is moved
# aside first and removed once the new one is in place, or put back if the
# rename fails. A failure leaves path as it was and nothing beside it.
act_tariff_replace <- function(path, write) {
  target <- act_tariff_target(path)
  full <- normalizePath(path, mustWork = FALSE)
  parent <- dirname(full)
  if (
    !dir.exists(parent) &&
      !suppressWarnings(dir.create(parent, recursive = TRUE))
  ) {
    abort_data(sprintf("cannot create directory %s", parent))
  }
  tmp <- tempfile(paste0(".", basename(full), ".new"), tmpdir = parent)
  if (!suppressWarnings(dir.create(tmp))) {
    abort_data(sprintf("cannot create a directory in %s", parent))
  }
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  tryCatch(write(tmp), error = function(e) {
    abort_data(sprintf("cannot write the tariff: %s", conditionMessage(e)))
  })
  old <- NULL
  if (target != "absent") {
    old <- tempfile(paste0(".", basename(full), ".old"), tmpdir = parent)
    if (!suppressWarnings(file.rename(full, old))) {
      abort_data(sprintf("cannot replace %s", path))
    }
  }
  if (!suppressWarnings(file.rename(tmp, full))) {
    if (!is.null(old)) {
      file.rename(old, full)
    }
    abort_data(sprintf("cannot move the tariff into %s", path))
  }
  if (!is.null(old)) {
    unlink(old, recursive = TRUE)
  }
  invisible(target)
}

#' Export a tariff
#'
#' Writes one CSV table per factor term of the fit, a `base_rate.csv`, and
#' one JSON file, `tariff.json`. A rating engine can reprice from the tables
#' alone: rate = base rate x product of the term relativities.
#'
#' Each table is what [act_relativities()] returns: variable, level, merged
#' group, relativity, s.e. and refit interval. It has a row for every level
#' of the factor; an empty one is priced as the level it joined (see
#' [act_fit()]) and flagged in its `empty` column, also for the `fit` of an
#' [act_refit()], whose collapsed terms keep a row per raw level. The tables
#' and the base rate come from the unpenalised refit on the selected
#' structure, one refit for every table, so a streamed fit's source is read
#' once more.
#'
#' The table of term k of the formula is `tariff_<k>_<label>.csv`, its label
#' the term's expression with every byte outside `A-Za-z0-9_.-` replaced by
#' `_` and cut to 32 bytes, so the names are distinct on a case-insensitive
#' filesystem and valid on every one: `t_nominal(relevel(region, "west"))`
#' as the fourth term writes `tariff_4_relevel_region___west__.csv`.
#'
#' `tariff.json` maps each term to its file in `files` and states the rule
#' in `file_naming`. It also records the package version, family, its
#' `link`, the Tweedie variance `power` (`null` for other families) and,
#' when [act_tweedie()] chose it, the profile it was chosen by (`tweedie`:
#' `power`, `grid`, `loglik`, else `null`), formula, \eqn{\lambda}{lambda},
#' whether the penalty was scaled (`scale`, see [act_fit()]), the kept
#' training rows' count and total exposure (the sum of `exp(offset)` over
#' them, so the row count when there is no offset), the base rate, the
#' exported coefficients and a hash of the coefficient vector, and per term
#' the levels that had no rows in the fit (`empty_levels`). `tables` and
#' `empty_levels` are JSON objects keyed by variable, `{}` for a tariff with
#' no factor term left, and `files` an array.
#'
#' The tables price a fit with a log link and factor terms only: a fit with
#' another link, or with a surviving [t_linear()], [t_spline()], [t_inter()]
#' or [t_fixed()] term, is refused, and so is one whose numeric term has a
#' missing-value indicator (`na = "level"`), even when the term's own
#' coefficients are zero.
#'
#' Files are UTF-8 whatever the session's locale; a level name with a
#' control character is refused, as no CSV reader keeps it intact. Numbers
#' are written with 17 significant digits, which any correctly rounded
#' reader turns back into the same doubles; R's own [utils::read.csv()] does
#' so only on builds whose long double has a 64-bit mantissa, and can be one
#' unit in the last place off elsewhere (arm64 macOS, builds without long
#' double).
#'
#' The files are written into a new directory beside `path` and renamed into
#' place, so `path` never holds a partial export or a mix of two: a write
#' that fails is `zuactglm_error_data` and leaves `path` as it was. A
#' previous tariff at `path` is moved aside, then removed once the new one
#' is in place, so for that moment `path` does not exist.
#'
#' @inheritParams act_groups
#' @param path directory to write the tariff to: one that does not exist
#'   (it is created, with its parents), an empty one, or a previous tariff,
#'   which is replaced whole. A directory holding anything else (a file that
#'   is not one of a tariff's: a `tariff.json` that zuactglm wrote, a
#'   `base_rate.csv` and tables named by the rule above) is refused with
#'   `zuactglm_error_data` and left as it is.
#' @return Invisibly, a list: `files`, the paths written, and `document`,
#'   the R list that `tariff.json` serialises.
#' @examples
#' fit <- act_fit(
#'   claims ~ t_fused(driver_age, monotone = "decreasing") +
#'     t_nominal(region, penalty = "lasso"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20
#' )
#' out <- act_tariff(fit, file.path(tempdir(), "tariff"))
#' basename(out$files)
#' read.csv(out$files[2])
#' @family pricing
#' @export
act_tariff <- function(fit, path) {
  act_check_fit(fit, "act_tariff()")
  if (!is.character(path) || length(path) != 1L || !nzchar(path)) {
    abort_data("path must be one directory name")
  }
  # The tables price as base rate x product of relativities: true for a log
  # link and level tables only, so anything else is refused, not half
  # exported (#26). A term the lasso dropped is gone from the refit too.
  if (!identical(fit$family$link, "log")) {
    abort_data(sprintf("a tariff needs a log link, not %s", fit$family$link))
  }
  for (i in seq_along(fit$terms)) {
    tm <- fit$terms[[i]]
    if (tm$kind %in% c("nominal", "fused")) {
      next
    }
    st <- fit$structure[[i]]
    nms <- act_term_names(tm, st)
    if (
      tm$kind != "fixed" &&
        length(nms) &&
        all(abs(fit$coefficients[nms]) <= act_zero_tol)
    ) {
      next
    }
    # A numeric term whose own coefficients are zero still prices its
    # missing values through its indicator, which has no table (#58).
    what <- if (
      tm$kind %in%
        c("linear", "spline") &&
        identical(st$na, "level") &&
        all(abs(fit$coefficients[nms[-1L]]) <= act_zero_tol)
    ) {
      sprintf("the missing-value indicator of %s", act_term_var(fit, i))
    } else {
      sprintf("the %s term %s", tm$kind, act_term_var(fit, i))
    }
    abort_data(sprintf("a tariff has level tables only; %s has none", what))
  }
  rf <- act_refit(fit)
  base_rate <- fit$family$linkinv(rf$coefficients[["(Intercept)"]])
  factor_idx <- which(vapply(
    fit$terms,
    function(tm) tm$kind %in% c("nominal", "fused"),
    logical(1)
  ))
  tables <- lapply(factor_idx, function(i) act_relativities_of(fit, i, rf))
  names(tables) <- vapply(
    factor_idx,
    function(i) act_term_var(fit, i),
    character(1)
  )
  # A control character in a level does not survive a CSV reader (#27).
  for (v in names(tables)) {
    if (any(grepl("[\001-\037\177]", tables[[v]]$level, useBytes = TRUE))) {
      abort_data(sprintf("a level of %s contains a control character", v))
    }
  }
  # File names from the term's position and its label made portable, not
  # the label itself (#62, D45).
  table_files <- vapply(
    factor_idx,
    function(i) act_tariff_file(i, act_term_var(fit, i)),
    character(1)
  )
  doc <- list(
    package = "zuactglm",
    version = as.character(utils::packageVersion("zuactglm")),
    family = fit$family$family,
    # The link and the variance power say which model the tables price: a
    # Tweedie family is one per power, and act_tweedie(NULL) records the
    # profile it chose the power by (#109).
    link = fit$family$link,
    power = if (identical(fit$family$family, "Tweedie")) {
      fit$family$power
    } else {
      NULL
    },
    tweedie = if (is.null(fit$tweedie)) {
      NULL
    } else {
      list(
        power = fit$tweedie$power,
        grid = fit$tweedie$grid,
        loglik = fit$tweedie$loglik
      )
    },
    formula = paste(deparse(fit$formula), collapse = " "),
    lambda = fit$lambda,
    scale = !isFALSE(fit$scale), # a fit saved before fit$scale was scaled
    nrow = fit$nobs,
    exposure = fit$exposure_sum,
    base_rate = base_rate,
    coefficient_hash = act_coef_hash(rf$coefficients),
    coefficient_hash_algorithm = "FNV-1a-64 over the little-endian IEEE-754 doubles of the coefficients, in order",
    coefficients = as.list(rf$coefficients),
    empty_levels = act_json_object(lapply(tables, function(tab) {
      as.list(tab$level[tab$empty])
    })),
    file_naming = act_tariff_file_rule,
    files = lapply(seq_along(factor_idx), function(j) {
      list(
        term = factor_idx[j],
        variable = names(tables)[j],
        file = table_files[j]
      )
    }),
    tables = act_json_object(tables)
  )
  # The whole tariff is written into a new directory beside path and renamed
  # into place, so path never holds a mix of two exports or a partial one;
  # a previous tariff there is replaced whole, anything else refused (#80,
  # D46).
  names_out <- c(table_files, "base_rate.csv", "tariff.json")
  act_tariff_replace(path, function(dir) {
    for (j in seq_along(tables)) {
      act_write_csv(tables[[j]], file.path(dir, table_files[j]))
    }
    act_write_csv(
      data.frame(base_rate = base_rate),
      file.path(dir, "base_rate.csv")
    )
    writeLines(
      act_json_serialize(doc),
      file.path(dir, "tariff.json"),
      useBytes = TRUE
    ) # UTF-8 bytes
  })
  files <- file.path(path, names_out)
  invisible(list(files = files, document = doc))
}
