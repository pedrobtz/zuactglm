# act_fit() and its encoding: the formula's terms, batch assembly, the
# encoded design the C core reads, level joins, the §6.4 weights, the
# split-coding map and the group tables.

# The label of a term's expression, used as its key in coefficient names,
# group tables and relativity tables: one string however long the
# expression, so a term never splits into several names (#76).
act_term_label <- function(expr) deparse1(expr, collapse = " ")

# A term as its constructor and variables, t_spline(x) or t_inter(f, g), for
# messages that name a term among the formula's (#131).
act_term_call_label <- function(tm) {
  vars <- if (tm$kind == "inter") {
    c(tm$f, tm$g)
  } else if (is.null(tm$f)) {
    list(tm$x)
  } else {
    list(tm$f)
  }
  sprintf(
    "t_%s(%s)",
    tm$kind,
    paste(vapply(vars, act_term_label, character(1)), collapse = ", ")
  )
}

# Evaluates an expression of the model (a term's variable, the response, an
# offset) in data, then env. A base-R error, a missing column above all, is a
# data error that names the expression (#84); the package's own pass.
act_eval <- function(expr, data, env, what = act_term_label(expr)) {
  tryCatch(
    eval(expr, data, env),
    zuactglm_error = function(e) stop(e),
    error = function(e) {
      abort_data(sprintf("cannot evaluate %s: %s", what, conditionMessage(e)))
    }
  )
}

# The environment a fit's terms and response are evaluated in: the
# formula's, as for glm(), or fallback when it has none (#75).
act_formula_env <- function(formula, fallback) {
  env <- environment(formula)
  if (is.null(env)) fallback else env
}

act_parse_terms <- function(formula, env) {
  rhs <- formula[[length(formula)]]
  if (is.name(rhs)) {
    abort_data("act_fit() needs terms built from t_*() constructors")
  }
  flatten <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+"))) {
      c(flatten(e[[2]]), flatten(e[[3]]))
    } else {
      list(e)
    }
  }
  parts <- flatten(rhs)
  ctors <- c(
    "t_linear",
    "t_nominal",
    "t_inter",
    "t_fixed",
    "t_fused",
    "t_spline"
  )
  # A constructor written with the package's name, zuactglm::t_linear(x),
  # is the constructor (#82).
  head <- function(p) {
    h <- p[[1]]
    if (is.name(h)) {
      return(as.character(h))
    }
    if (
      is.call(h) &&
        length(h) == 3L &&
        as.character(h[[1]]) %in% c("::", ":::") &&
        identical(as.character(h[[2]]), "zuactglm")
    ) {
      return(as.character(h[[3]]))
    }
    ""
  }
  lapply(parts, function(p) {
    if (!is.call(p) || !head(p) %in% ctors) {
      abort_data("each formula term must be a t_*() constructor")
    }
    act_eval(p, NULL, env)
  })
}

# A factor (with NAs) as one with an explicit "(missing)" level, appended
# after the declared levels, which keep their order, their unused members and
# the ordered class (#41, D28).
act_factor <- function(x, what) {
  if (is.character(x)) {
    x <- factor(x)
  }
  if (!is.factor(x)) {
    abort_data(sprintf("%s must be a factor or character vector", what))
  }
  if (anyNA(x)) {
    levels(x) <- union(levels(x), "(missing)")
    x[is.na(x)] <- "(missing)"
  }
  x
}

# Batch source (D6): the function is called once per read and must return a
# data frame or a list of batches (data frames, or zuarrow record batches
# when zuarrow is available); they are assembled and run through the same
# engine as in-memory data. act_fit() and act_refit() both read a source
# through here (#30).
act_collect_batches <- function(source) {
  # A source that fails is a data error carrying its message (#84).
  read <- function() {
    tryCatch(
      source(),
      zuactglm_error = function(e) stop(e),
      error = function(e) {
        abort_data(sprintf(
          "the batch source failed: %s",
          conditionMessage(e)
        ))
      }
    )
  }
  batches <- read()
  # A bare data frame may be a generator's first chunk, one per call: it is
  # read once more and must be the same, or only that chunk would be fitted
  # (#95). A list of batches is the whole data by its shape.
  if (is.data.frame(batches) && !identical(read(), batches)) {
    abort_data(paste(
      "the data function returned a different data frame when called again: it must",
      "return the whole data, a data frame or a list of batches, the same on every call,",
      "not one chunk per call"
    ))
  }
  if (!is.list(batches) || is.data.frame(batches)) {
    batches <- list(batches)
  }
  batches <- lapply(batches, function(b) {
    if (is.data.frame(b)) {
      return(b)
    }
    if (requireNamespace("zuarrow", quietly = TRUE)) {
      conv <- tryCatch(zuarrow::arrow_to_r(b), error = function(e) NULL)
      if (is.data.frame(conv)) return(conv)
    }
    abort_data(
      "a batch is neither a data frame nor an arrow object zuarrow can convert"
    )
  })
  # rbind() matches columns by name, and refuses other names with a base
  # error (#84).
  for (k in seq_along(batches)[-1L]) {
    if (
      length(names(batches[[k]])) != length(names(batches[[1L]])) ||
        !setequal(names(batches[[k]]), names(batches[[1L]]))
    ) {
      abort_data(sprintf("batch %d has other columns than batch 1", k))
    }
  }
  do.call(rbind, act_batch_levels(batches))
}

# Gives every batch's factor columns one level set before the batches are
# bound, as rbind() would otherwise take the levels in order of appearance
# and move a level the first batch lacks to the end (#60, D36). An ordered
# factor must be ordered in every batch, and its levels are the one order
# consistent with every batch's own: batches that order two levels both
# ways, or that leave the order of two levels open, are refused. An
# unordered factor takes an order consistent with every batch's where one
# exists, any choice left open going to the level seen first.
act_batch_levels <- function(batches) {
  if (length(batches) < 2L) {
    return(batches)
  }
  cols <- unique(unlist(lapply(batches, names)))
  for (nm in cols) {
    is_f <- vapply(batches, function(b) is.factor(b[[nm]]), logical(1))
    if (!any(is_f)) {
      next
    }
    blank <- vapply(
      batches,
      function(b) !is.null(b[[nm]]) && all(is.na(b[[nm]])),
      logical(1)
    )
    if (any(!is_f & !blank)) {
      abort_data(sprintf(
        "the column %s is a factor in some batches and not in others",
        nm
      ))
    }
    ord <- vapply(batches[is_f], function(b) is.ordered(b[[nm]]), logical(1))
    if (any(ord) && !all(ord)) {
      abort_data(sprintf(
        "the column %s is an ordered factor in some batches and not in others",
        nm
      ))
    }
    sets <- lapply(batches[is_f], function(b) levels(b[[nm]]))
    if (all(vapply(sets, identical, logical(1), sets[[1L]]))) {
      next
    }
    lv <- act_merge_levels(sets, all(ord), nm)
    batches <- lapply(batches, function(b) {
      b[[nm]] <- factor(as.character(b[[nm]]), levels = lv, ordered = all(ord))
      b
    })
  }
  batches
}

# One level order consistent with each batch's (sets, each in its own
# order), by a topological sort of the precedence its adjacent levels give.
# With ordered, every step must be forced: two levels never ordered against
# each other, or ordered both ways, are a data error. Otherwise an open
# choice, or a cycle, takes the level seen first.
act_merge_levels <- function(sets, ordered, name) {
  all_lv <- unique(unlist(sets))
  n <- length(all_lv)
  from <- integer(0)
  to <- integer(0)
  for (s in sets) {
    if (length(s) > 1L) {
      i <- match(s, all_lv)
      from <- c(from, i[-length(i)])
      to <- c(to, i[-1L])
    }
  }
  indeg <- tabulate(to, nbins = n)
  done <- logical(n)
  out <- integer(0)
  for (step in seq_len(n)) {
    ready <- which(!done & indeg == 0L)
    if (ordered && length(ready) != 1L) {
      abort_data(sprintf(
        if (length(ready)) {
          "the batches do not fix the order of the levels of %s; declare every level in every batch"
        } else {
          "the batches order the levels of %s in conflicting ways"
        },
        name
      ))
    }
    nxt <- if (length(ready)) ready[1L] else which(!done)[1L]
    done[nxt] <- TRUE
    out <- c(out, nxt)
    indeg <- indeg - tabulate(to[from == nxt], nbins = n)
  }
  all_lv[out]
}

# The offset as act_fit(), act_refit() and the holdout of act_lift(),
# act_gini() and act_compare() read it: numeric, one per row of the data it
# is evaluated on, never recycled (#73). A non-finite value drops its row.
act_offset <- function(expr, data, env, n) {
  if (is.null(expr)) {
    return(rep(0, n))
  }
  offset <- act_eval(expr, data, env, "the offset")
  if (!is.numeric(offset) || length(offset) != n) {
    abort_data("offset must be numeric, one per row")
  }
  offset
}

# The prior weights as act_fit() and act_refit() read them: one finite,
# non-negative number per row, as glm() refuses a negative weight (#82). A
# row of weight 0 is dropped and counted (§6.2).
act_prior_weights <- function(weights, n) {
  if (
    !is.numeric(weights) ||
      length(weights) != n ||
      any(!is.finite(weights)) ||
      any(weights < 0)
  ) {
    abort_data(paste(
      "weights must be finite and non-negative, one per row;",
      "a row of weight 0 is dropped"
    ))
  }
  weights
}

# The response and prior weights the engine reads, from the response as
# given and the prior weights, for act_fit(), act_refit() and the holdout
# of act_lift() and act_gini() (#59). A two-column binomial response
# cbind(successes, failures) is read as binomial()$initialize reads it: the
# proportion of successes, its trials multiplied into the prior weights,
# and a row with no trials at proportion 0 and weight 0, which the fit drops
# and counts. total is each row's own total, the successes of a cbind()
# response, and trials is 1 per row for a one-column response.
#
# The response must be finite, and a cbind() one non-negative counts read
# by a binomial family. With domain, the family's initialize runs once on
# the response as given, as glm() runs it, with the rows the fit drops at
# weight 0: its checks of the family's domain (no negative Poisson count, no
# Gamma amount <= 0, a binomial proportion in [0, 1]) refuse the response
# as a data error (#83), and its warnings are glm()'s; quiet mutes them for
# data a fit has already read.
act_response <- function(y, weights, family, domain = TRUE, quiet = FALSE) {
  n <- length(weights)
  two <- is.matrix(y) && ncol(y) == 2L
  if (two) {
    if (!family$family %in% c("binomial", "quasibinomial")) {
      abort_data(sprintf(
        "a two-column response cbind(successes, failures) needs a binomial family, not %s",
        family$family
      ))
    }
    if (!is.numeric(y) || nrow(y) != n || any(!is.finite(y)) || any(y < 0)) {
      abort_data(
        "a cbind(successes, failures) response must be finite, non-negative counts, one row per row of data"
      )
    }
  } else if (!is.numeric(y) || length(y) != n || any(!is.finite(y))) {
    abort_data(
      "the response must be a numeric vector of finite values, one per row of data"
    )
  }
  if (domain) {
    act_initialize(
      family,
      y,
      ifelse(is.finite(weights) & weights > 0, weights, 0),
      quiet
    )
  }
  if (!two) {
    return(list(y = y, weights = weights, total = y, trials = rep(1, n)))
  }
  trials <- y[, 1L] + y[, 2L]
  list(
    y = ifelse(trials == 0, 0, y[, 1L] / trials),
    weights = weights * trials,
    total = y[, 1L],
    trials = trials
  )
}

# A nominal term's factor, through the refit's level map when it has one: a
# refit's collapsed fused or lasso-merged term maps each raw level to its
# group, so the refit scores raw data (#30). A raw level the map lacks is
# unseen in the fit.
act_term_factor <- function(
  tm,
  data,
  env,
  what,
  x = act_eval(tm$f, data, env)
) {
  f <- act_factor(x, what)
  if (is.null(tm$map)) {
    return(f)
  }
  raw <- as.character(f)
  if (any(!raw %in% names(tm$map))) {
    abort_data(sprintf(
      "newdata has a level unseen in the fit: %s",
      act_term_label(tm$f)
    ))
  }
  factor(unname(tm$map[raw]), levels = tm$map_levels)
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

# Rows and prior weight per declared level over the kept rows. A level with
# no kept row is empty (#36).
act_level_weights <- function(f, levels, keep, weights) {
  idx <- factor(
    match(as.character(f[keep]), levels),
    levels = seq_along(levels)
  )
  w <- tapply(weights[keep], idx, sum)
  w[is.na(w)] <- 0
  list(n = tabulate(idx, nbins = length(levels)), w = unname(as.vector(w)))
}

# The base of a factor is its most-exposed level unless base = says otherwise,
# and it must have rows (§6.3, #36). ex is act_level_weights() of the factor.
# For a nominal or fused term (missing) is never the default base, and a
# fused term cannot take it as its base, as it is off the chain (D28).
act_base <- function(levels, ex, base, what, kind = "inter") {
  if (!is.null(base)) {
    if (!base %in% levels) {
      abort_data("base level is not a level of the factor")
    }
    if (kind == "fused" && base == "(missing)") {
      abort_data(sprintf(
        "the base of %s cannot be (missing), which is off its chain",
        what
      ))
    }
    if (ex$n[match(base, levels)] == 0L) {
      abort_data(sprintf("the base level %s of %s has no rows", base, what))
    }
    return(base)
  }
  w <- ex$w
  if (kind != "inter") {
    w[levels == "(missing)"] <- -Inf
  }
  levels[which.max(w)]
}

# Where each declared level is estimated (D25, #36), as a map from level to
# level: a level with rows is its own. An empty nominal level joins the base.
# A maximal run of empty fused levels joins one neighbour: the more exposed
# of the nearest levels with rows on either side of the run, the one toward
# the base on a tie, or the only neighbour at an end of the order. The runs
# are taken on the chain alone: a fused term's (missing) is off it, and joins
# the base when empty (D28, #41).
act_join_levels <- function(kind, levels, base, ex) {
  join <- stats::setNames(levels, levels)
  empty <- ex$n == 0L
  if (!any(empty)) {
    return(join)
  }
  if (kind != "fused") {
    join[empty] <- base
    return(join)
  }
  miss <- levels == "(missing)"
  join[miss & empty] <- base
  chain <- which(!miss)
  lv <- levels[chain]
  empty <- empty[chain]
  w <- ex$w[chain]
  p <- match(base, lv)
  runs <- rle(empty)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  for (r in which(runs$values)) {
    i <- starts[r]
    j <- ends[r]
    below <- if (i > 1L) i - 1L else NA_integer_
    above <- if (j < length(lv)) j + 1L else NA_integer_
    to <- if (is.na(below)) {
      above
    } else if (is.na(above)) {
      below
    } else if (w[below] > w[above]) {
      below
    } else if (w[above] > w[below]) {
      above
    } else if (p < i) {
      below
    } else {
      above
    }
    join[chain[i:j]] <- lv[to]
  }
  join
}

# A factor term's level map; a structure without one estimates every level.
act_join <- function(st) {
  if (is.null(st$join)) stats::setNames(st$levels, st$levels) else st$join
}

# The levels a factor term estimates, in level order: those with rows.
act_est_levels <- function(st) {
  st$levels[unname(act_join(st)) == st$levels]
}

# The cells of an interaction against its bases, in the C core's order
# (left level major), and those the fit estimates (the ones with rows).
act_inter_keys <- function(st) {
  paste(
    rep(setdiff(st$levels_f, st$base_f), each = length(st$levels_g) - 1L),
    rep(setdiff(st$levels_g, st$base_g), times = length(st$levels_f) - 1L),
    sep = ":"
  )
}
act_inter_cells <- function(st) {
  if (is.null(st$cells)) {
    seq_len((length(st$levels_f) - 1L) * (length(st$levels_g) - 1L))
  } else {
    st$cells
  }
}

# The declared levels with no kept rows (cells, for an interaction), one
# entry per factor term, named by the term (#36).
act_empty_levels <- function(terms, structs) {
  out <- list()
  for (i in seq_along(terms)) {
    tm <- terms[[i]]
    st <- structs[[i]]
    if (tm$kind %in% c("nominal", "fused")) {
      join <- act_join(st)
      out <- c(
        out,
        stats::setNames(
          list(names(join)[unname(join) != names(join)]),
          act_term_label(tm$f)
        )
      )
    } else if (tm$kind == "inter") {
      keys <- act_inter_keys(st)
      out <- c(
        out,
        stats::setNames(
          list(keys[setdiff(seq_along(keys), act_inter_cells(st))]),
          paste(act_term_label(tm$f), act_term_label(tm$g), sep = ":")
        )
      )
    } else if (
      tm$kind %in%
        c("linear", "spline") &&
        isTRUE(st$na %in% c("level", "empty"))
    ) {
      # A numeric term with missing values has a (missing) level of a kind,
      # its indicator, which is empty when no kept row has one (#68).
      out <- c(
        out,
        stats::setNames(
          list(if (st$na == "empty") "(missing)" else character(0)),
          act_term_label(tm$x)
        )
      )
    }
  }
  out
}

# The missing-value indicator of a numeric term (§6.7): "level" when it has
# one, "none" when not, and "empty" when every row with a missing value was
# dropped. At fit time (st NULL) the term has one when it says na = "level"
# and a kept row has a missing value. An empty indicator is not a column: a
# missing value is priced with the term at 0, as an empty (missing) factor
# level joins the base (D33, #68). Against a fit's structure the term has
# the fit's indicator, whatever the data holds, so newdata without a missing
# value keeps the column at 0, and a missing value where the fit has no
# indicator is refused, naming the term (#58).
act_numeric_na <- function(tm, st, x, keep) {
  if (is.null(st)) {
    if (!anyNA(x)) {
      return("none")
    }
    if (tm$na == "error") {
      abort_data(sprintf(
        "missing value in the numeric term %s without na = \"level\"",
        act_term_label(tm$x)
      ))
    }
    return(if (anyNA(x[keep])) "level" else "empty")
  }
  na <- if (is.null(st$na)) "none" else st$na
  if (na == "none" && anyNA(x)) {
    abort_data(sprintf(
      "newdata has a missing value of %s, which had none in the fit",
      act_term_label(tm$x)
    ))
  }
  na
}

# The missing-value indicator of a numeric term x, as act_numeric_na()
# decides it, and its column over the kept rows: unpenalised, and before
# the term's own columns. specs is the indicator's spec in a list, or an
# empty list when the term has none.
act_numeric_indicator <- function(tm, st, x, keep) {
  na <- act_numeric_na(tm, st, x, keep)
  specs <- if (na == "level") {
    list(list(
      kind = "linear",
      name = paste0(act_term_label(tm$x), "(missing)"),
      values = as.numeric(is.na(x))[keep],
      penalty = "none",
      weight = 1,
      bound = "none",
      indicator = TRUE
    ))
  } else {
    list()
  }
  list(na = na, specs = specs)
}

# The per-kind encoders of act_encode(). Each takes a term, its structure in
# the fit (NULL at fit time), the data and the kept rows, and returns specs,
# the term's encoded columns in layout order (a list of specs), and struct,
# the term's structure; a fixed term returns its rows' log relativities as
# fixed instead.

act_encode_linear <- function(tm, st, data, env, keep) {
  x <- act_eval(tm$x, data, env)
  if (!is.numeric(x) || length(x) != NROW(data)) {
    abort_data("a linear term is one numeric column")
  }
  x <- as.double(x) # the C core reads doubles; an integer column is its double (#34)
  ind <- act_numeric_indicator(tm, st, x, keep)
  x[is.na(x)] <- 0
  struct <- list(kind = "linear", na = ind$na)
  # A refit whose selected structure kept the indicator alone (#58).
  if (isTRUE(tm$indicator_only)) {
    struct$indicator_only <- TRUE
    return(list(specs = ind$specs, struct = struct))
  }
  own <- list(
    kind = "linear",
    name = act_term_label(tm$x),
    values = x[keep],
    penalty = tm$penalty,
    weight = tm$weight,
    bound = tm$bound
  )
  list(specs = c(ind$specs, list(own)), struct = struct)
}

# A nominal or fused term.
act_encode_factor <- function(tm, st, data, env, keep, weights) {
  if (tm$kind == "nominal") {
    f <- act_term_factor(tm, data, env, "a nominal term")
  } else {
    # A fused term's chain is its factor's level order, which a
    # character vector does not declare: factor() would sort it
    # alphabetically, and "5-10" would follow "20-30" (#105). predict()
    # reads it against the fit's levels, so only the fit refuses it.
    x <- act_eval(tm$f, data, env)
    if (is.null(st) && is.character(x)) {
      abort_data(sprintf(
        paste(
          "t_fused(%s) needs a factor: its level order is the chain of adjacent levels",
          "the lasso fuses, and a character vector has none; use",
          "factor(x, levels = ...) with the levels in order"
        ),
        act_term_label(tm$f)
      ))
    }
    # A refit's fused term on its groups reads them through its map (#78).
    f <- act_term_factor(tm, data, env, "a fused term", x)
    if (!is.ordered(f)) f <- factor(f, levels = levels(f), ordered = TRUE)
  }
  lvls <- if (is.null(st)) levels(f) else st$levels
  if (!is.null(st) && any(!as.character(f) %in% c(lvls, NA))) {
    abort_data(sprintf(
      "newdata has a level unseen in the fit: %s",
      act_term_label(tm$f)
    ))
  }
  # Every declared level stays in the structure; one with no kept rows
  # is estimated as the level the rule joins it to, through the level
  # map, so the C core never sees it (D25, #36).
  if (is.null(st)) {
    what <- sprintf("the %s term %s", tm$kind, act_term_label(tm$f))
    ex <- act_level_weights(f, lvls, keep, weights)
    if (sum(ex$n > 0L) < 2L) {
      abort_data(sprintf("%s has fewer than two levels with rows", what))
    }
    base <- act_base(lvls, ex, tm$base, what, tm$kind)
    join <- act_join_levels(tm$kind, lvls, base, ex)
  } else {
    base <- st$base
    join <- act_join(st)
  }
  est <- lvls[unname(join) == lvls]
  struct <- list(kind = tm$kind, levels = lvls, base = base, join = join)
  if (tm$kind == "fused") {
    struct$monotone <- tm$monotone
  }
  spec <- list(
    kind = tm$kind,
    name = act_term_label(tm$f),
    levels = est,
    base = base,
    codes = act_codes(unname(join[as.character(f[keep])]), est, base)
  )
  if (tm$kind == "fused") {
    spec$monotone <- tm$monotone
  }
  list(
    specs = list(c(spec, list(penalty = tm$penalty, weight = tm$weight))),
    struct = struct
  )
}

# The knots of a spline term at fit time: the user's, sorted, or the
# boundary knots at the observed values' range and the interior ones at
# their quantiles.
act_spline_knots <- function(tm, xk, observed, ord) {
  if (!is.null(tm$knots)) {
    # splineDesign() sorts the knots; sorted here, the boundary knots
    # below are the basis's (#56).
    if (!is.numeric(tm$knots) || any(!is.finite(tm$knots))) {
      abort_data(sprintf(
        "the knots of %s must be finite numbers",
        act_term_label(tm$x)
      ))
    }
    return(sort(as.double(tm$knots)))
  }
  # The knots come from the observed values alone, never from the
  # place a missing value is put (#68).
  xo <- xk[observed]
  if (!length(xo)) {
    abort_data(sprintf(
      "the spline term %s has no observed value to place knots",
      act_term_label(tm$x)
    ))
  }
  n_int <- max(tm$df - ord, 0L)
  interior <- if (n_int > 0L) {
    stats::quantile(
      xo,
      probs = seq_len(n_int) / (n_int + 1),
      names = FALSE,
      type = 7
    )
  } else {
    numeric(0)
  }
  # Values tied on a few points (most of them 0, say) put several
  # quantiles on one value, and a knot repeated there leaves the
  # basis rank-deficient: a data problem, refused as one, not a
  # Hessian that fails later as non-convergence (#113).
  if (any(diff(c(range(xo)[1], interior, range(xo)[2])) <= 0)) {
    abort_data(sprintf(
      paste(
        "the quantile knots of %s repeat: its values are tied on too few points for",
        "df = %d; give a smaller df, or knots = at distinct values"
      ),
      act_term_label(tm$x),
      tm$df
    ))
  }
  c(rep(range(xo)[1], ord), interior, rep(range(xo)[2], ord))
}

act_encode_spline <- function(tm, st, data, env, keep) {
  x <- act_eval(tm$x, data, env)
  if (!is.numeric(x) || length(x) != NROW(data)) {
    abort_data("a spline term is one numeric column")
  }
  ind <- act_numeric_indicator(tm, st, x, keep)
  xk <- x[keep]
  observed <- !is.na(xk)
  ord <- 4L
  knots <- if (is.null(st)) {
    act_spline_knots(tm, xk, observed, ord)
  } else {
    st$knots
  }
  if (length(knots) != tm$df + ord) {
    abort_data("knots must give exactly df B-spline basis columns")
  }
  # The basis is zero outside the boundary knots, which with the first
  # column dropped would price the left end (#56). The fit's own values
  # must lie inside them; a later value outside is priced at the nearer
  # boundary knot, the curve held constant beyond them (D31).
  lo <- knots[ord]
  hi <- knots[length(knots) - ord + 1L]
  if (is.null(st) && any(xk[observed] < lo | xk[observed] > hi)) {
    abort_data(sprintf(
      "values of %s lie outside its boundary knots %s and %s",
      act_term_label(tm$x),
      format(lo),
      format(hi)
    ))
  }
  # A missing value is placed at the lower boundary knot, whose basis row
  # is zero once the first column is dropped: the indicator carries its
  # whole effect, and an empty indicator prices it with the term at 0
  # (D33, #68).
  xk[!observed] <- lo
  xk <- pmin(pmax(xk, lo), hi)
  # B-splines sum to one, so with the intercept one column is redundant;
  # the first is dropped (the span, and hence the fitted values, are
  # unchanged) and the fit stays identified without a penalty. Dropping
  # the first also makes monotone bounds on the kept coefficients a bound
  # on every first difference of the full coefficient vector.
  # The basis is built once the coefficients are counted against
  # max_coef, by act_spline_blocks() (#114).
  struct <- list(
    kind = "spline",
    knots = knots,
    ord = ord,
    df = tm$df - 1L,
    monotone = tm$monotone,
    na = ind$na
  )
  own <- list(
    kind = "spline",
    name = act_term_label(tm$x),
    block = NULL,
    xk = xk,
    knots = knots,
    ord = ord,
    df = tm$df - 1L,
    monotone = tm$monotone,
    penalty = tm$penalty,
    weight = tm$weight
  )
  list(specs = c(ind$specs, list(own)), struct = struct)
}

act_encode_inter <- function(tm, st, data, env, keep, weights) {
  f <- act_factor(act_eval(tm$f, data, env), "an interaction term")
  g <- act_factor(act_eval(tm$g, data, env), "an interaction term")
  lf <- if (is.null(st)) levels(f) else st$levels_f
  lg <- if (is.null(st)) levels(g) else st$levels_g
  if (
    !is.null(st) &&
      (any(!as.character(f) %in% c(lf, NA)) ||
        any(!as.character(g) %in% c(lg, NA)))
  ) {
    abort_data("newdata has a level unseen in the fit")
  }
  name <- paste(act_term_label(tm$f), act_term_label(tm$g), sep = ":")
  what <- sprintf("the interaction %s", name)
  bf <- if (is.null(st)) {
    act_base(lf, act_level_weights(f, lf, keep, weights), NULL, what)
  } else {
    st$base_f
  }
  bg <- if (is.null(st)) {
    act_base(lg, act_level_weights(g, lg, keep, weights), NULL, what)
  } else {
    st$base_g
  }
  # One code per cell with rows, numbered in the C core's cell order; a
  # cell with no kept rows joins the base, so it is never a column (D25,
  # #36). With every cell present the codes are the core's cell indices.
  left <- act_codes(f[keep], lf, bf)
  right <- act_codes(g[keep], lg, bg)
  cell <- ifelse(
    left > 0L & right > 0L,
    (left - 1L) * (length(lg) - 1L) + right,
    0L
  )
  cells <- if (is.null(st)) {
    which(tabulate(cell, nbins = (length(lf) - 1L) * (length(lg) - 1L)) > 0L)
  } else {
    act_inter_cells(st)
  }
  if (!length(cells)) {
    abort_data(sprintf(
      "%s has no cell with rows outside its base levels",
      what
    ))
  }
  codes <- match(cell, cells)
  codes[is.na(codes)] <- 0L
  struct <- list(
    kind = "inter",
    levels_f = lf,
    levels_g = lg,
    base_f = bf,
    base_g = bg,
    cells = cells
  )
  spec <- list(
    kind = "inter",
    name = name,
    levels_f = lf,
    levels_g = lg,
    base_f = bf,
    base_g = bg,
    cells = cells,
    codes = as.integer(codes),
    penalty = tm$penalty,
    weight = tm$weight
  )
  list(specs = list(spec), struct = struct)
}

# The relativities enter as an offset of their logs (§4.2, §5.1, #43);
# a missing value is the (missing) level and needs its own relativity.
act_encode_fixed <- function(tm, data, env, keep) {
  f <- act_factor(act_eval(tm$f, data, env), "a fixed term")
  rel <- tm$relativities
  if (
    !is.numeric(rel) || is.null(names(rel)) || !all(levels(f) %in% names(rel))
  ) {
    abort_data(sprintf(
      "t_fixed() relativities must be named by every level of %s",
      act_term_label(tm$f)
    ))
  }
  rel <- rel[levels(f)]
  if (any(!is.finite(rel) | rel <= 0)) {
    abort_data(sprintf(
      "t_fixed() relativities of %s must be positive and finite",
      act_term_label(tm$f)
    ))
  }
  list(specs = list(), fixed = unname(log(rel)[as.integer(f)[keep]]))
}

# The column layout of the specs: each one's width, its stride for the C
# core (see src/core/zag_accumulate.h) and its offset, and k, the
# coefficient count.
act_layout <- function(specs) {
  widths <- integer(0)
  strides <- integer(0)
  offsets <- integer(0)
  k <- 0L
  for (s in specs) {
    w <- switch(
      s$kind,
      linear = 1L,
      nominal = length(s$levels) - 1L,
      fused = length(s$levels) - 1L,
      spline = s$df,
      inter = length(s$cells)
    )
    # An interaction is coded by cell, so the core reads it as a factor.
    st <- switch(
      s$kind,
      linear = -1L,
      nominal = 0L,
      fused = 0L,
      spline = -2L,
      inter = 0L
    )
    offsets <- c(offsets, k)
    widths <- c(widths, as.integer(w))
    strides <- c(strides, as.integer(st))
    k <- k + w
  }
  list(widths = widths, strides = strides, offsets = offsets, k = k)
}

# A model too large for max_coef is refused before its spline bases, n
# rows by df columns each, are built (§4.5, #114). spec_term gives the
# formula term of each spec, 0 for the intercept.
act_check_max_coef <- function(terms, layout, spec_term, max_coef) {
  k <- layout$k
  if (k <= max_coef) {
    return(invisible())
  }
  # The terms by their coefficient count, largest first, ties in formula
  # order; the condition carries them all, the message the three largest.
  per <- vapply(
    seq_along(terms),
    function(i) sum(layout$widths[spec_term == i]),
    integer(1)
  )
  names(per) <- vapply(terms, act_term_call_label, character(1))
  per <- per[per > 0L]
  per <- per[order(-per, seq_along(per))]
  top <- utils::head(per, 3L)
  each <- sprintf("%s (%d)", names(top), top)
  each[1L] <- sprintf("%s (%d coefficients)", names(top)[1L], top[[1L]])
  listed <- if (length(each) > 1L) {
    paste(
      paste(each[-length(each)], collapse = ", "),
      "and",
      each[length(each)]
    )
  } else {
    each
  }
  abort_size(
    sprintf(
      "%d coefficients exceed max_coef = %d; the largest %s %s",
      k,
      max_coef,
      if (length(top) > 1L) "terms are" else "term is",
      listed
    ),
    coefficients = k,
    max_coef = max_coef,
    terms = per
  )
}

# The B-spline basis block of every spline spec, n rows by df columns, in
# place of the values and knots it is built from.
act_spline_blocks <- function(specs) {
  for (j in seq_along(specs)) {
    s <- specs[[j]]
    if (s$kind != "spline") {
      next
    }
    # splineDesign() refuses no values; zero rows are a basis with none (#84).
    s$block <- if (length(s$xk)) {
      splines::splineDesign(s$knots, s$xk, s$ord)[, -1L, drop = FALSE]
    } else {
      matrix(0, 0L, s$df)
    }
    s$xk <- NULL
    s$knots <- NULL
    s$ord <- NULL
    specs[[j]] <- s
  }
  specs
}

# Build the encoded design for the kept rows. When structs is given (from a
# fit), levels and bases come from it and unseen factor levels are refused.
act_encode <- function(
  terms,
  structs,
  data,
  env,
  offset,
  weights,
  max_coef = Inf
) {
  keep <- is.finite(offset) & is.finite(weights) & weights > 0
  dropped <- sum(!keep)

  specs <- list(list(
    kind = "linear",
    name = "(Intercept)",
    values = rep(1, sum(keep)),
    penalty = "none",
    weight = 1,
    bound = "none"
  ))
  struct <- vector("list", length(terms))
  fixed_offset <- rep(0, sum(keep))
  # The formula term each spec comes from, 0 for the intercept, so the
  # max_coef refusal can name the largest terms (§4.5, #131).
  spec_term <- 0L
  for (i in seq_along(terms)) {
    spec_term <- c(spec_term, rep(i - 1L, length(specs) - length(spec_term)))
    tm <- terms[[i]]
    # A fixed term has no penalty: it is estimated by no one (#43).
    if (tm$kind != "fixed" && !tm$penalty %in% c("none", "lasso", "ridge")) {
      abort_data("penalty must be \"none\", \"lasso\" or \"ridge\"")
    }
    st <- if (is.null(structs)) NULL else structs[[i]]
    part <- switch(
      tm$kind,
      linear = act_encode_linear(tm, st, data, env, keep),
      nominal = ,
      fused = act_encode_factor(tm, st, data, env, keep, weights),
      spline = act_encode_spline(tm, st, data, env, keep),
      inter = act_encode_inter(tm, st, data, env, keep, weights),
      fixed = act_encode_fixed(tm, data, env, keep)
    )
    # A fixed term has no structure and keeps its slot NULL.
    if (!is.null(part$struct)) {
      struct[[i]] <- part$struct
    }
    specs <- c(specs, part$specs)
    if (!is.null(part$fixed)) fixed_offset <- fixed_offset + part$fixed
  }

  spec_term <- c(
    spec_term,
    rep(length(terms), length(specs) - length(spec_term))
  )
  layout <- act_layout(specs)
  act_check_max_coef(terms, layout, spec_term, max_coef)
  list(
    specs = act_spline_blocks(specs),
    structure = struct,
    widths = layout$widths,
    strides = layout$strides,
    offsets = layout$offsets,
    k = layout$k,
    dropped = dropped,
    keep = keep,
    fixed_offset = fixed_offset
  )
}

# The per-term columns the C core reads: a linear term's values, a spline's
# basis block, and the level codes of nominal, fused and interaction terms.
act_cols <- function(enc) {
  lapply(enc$specs, function(s) {
    if (s$kind == "linear") {
      s$values
    } else if (s$kind == "spline") {
      s$block
    } else {
      s$codes
    } # nominal, fused and interaction codes
  })
}

# eta = offset + X beta from the sparse encoding, never a dense matrix, in C
# (zag_eta: term by term, a spline's products summed in column order, each
# row on its own, so the thread count never changes a value; #39).
# include_fixed adds the t_fixed() offsets, which are rating factors of the
# tariff and so are in the fit and in predict(); only the call's offset
# (exposure) is left out of predict() (D29).
act_eta <- function(enc, beta, offset, include_fixed = TRUE, threads = 1L) {
  base <- offset + if (include_fixed) enc$fixed_offset else 0
  act_eta_at(enc, beta, base, threads)
}

# The linear predictor from its base, the offset plus any fixed terms, which
# an IRLS loop forms once rather than at every step (#39).
act_eta_at <- function(enc, beta, base, threads = 1L) {
  .Call(
    C_zag_eta_rows,
    enc$widths,
    enc$strides,
    act_cols(enc),
    as.double(beta),
    as.double(base),
    as.integer(threads)
  )
}

# The coefficient names of one term, from the term and its structure, in the
# order act_encode() lays out its columns: a numeric term's missing-value
# indicator first. The one naming helper of the fit, the refit and the
# tariff (#58).
act_term_names <- function(tm, st) {
  if (tm$kind %in% c("linear", "spline")) {
    var <- act_term_label(tm$x)
    ind <- if (identical(st$na, "level")) {
      paste0(var, "(missing)")
    } else {
      character(0)
    }
    if (isTRUE(st$indicator_only)) {
      ind
    } else {
      c(
        ind,
        if (tm$kind == "linear") var else paste0(var, "[", seq_len(st$df), "]")
      )
    }
  } else if (tm$kind %in% c("nominal", "fused")) {
    paste0(act_term_label(tm$f), " ", setdiff(act_est_levels(st), st$base))
  } else if (tm$kind == "inter") {
    paste0(
      act_term_label(tm$f),
      ":",
      act_term_label(tm$g),
      " ",
      act_inter_keys(st)[act_inter_cells(st)]
    )
  } else {
    character(0)
  }
}

act_coef_names <- function(terms, structs) {
  c(
    "(Intercept)",
    unlist(lapply(seq_along(terms), function(i) {
      act_term_names(terms[[i]], structs[[i]])
    }))
  )
}

# §6.4 (D10) unit penalty weights per coefficient, in level/basis space.
# π_j is level j's share of the null-fit IRLS weight. A linear column is
# standardised by its weighted sd; a spline term by one scale, the root mean
# of its basis columns' weighted variances, on every coefficient of the term,
# so that its basis stays the raw B-splines (D30, #57). Returns a list with
# the per-spec unit weights.
act_scale_weights <- function(enc, w_null) {
  wsum <- sum(w_null)
  unit <- vector("list", length(enc$specs))
  for (j in seq_along(enc$specs)) {
    s <- enc$specs[[j]]
    if (identical(s$penalty, "none")) {
      unit[[j]] <- rep(1, enc$widths[j])
      next
    }
    if (s$kind == "linear") {
      v <- s$values
      m <- sum(w_null * v) / wsum
      sd_j <- sqrt(sum(w_null * (v - m)^2) / wsum)
      if (!is.finite(sd_j) || sd_j <= 0) {
        abort_data(sprintf("a penalised linear term is constant: %s", s$name))
      }
      unit[[j]] <- sd_j
    } else if (s$kind %in% c("nominal", "fused")) {
      codes <- s$codes
      share <- tapply(w_null, codes, sum) / wsum
      share[is.na(share)] <- 0
      lev <- setdiff(s$levels, s$base) # code i is lev[i]
      if (s$kind == "nominal") {
        unit[[j]] <- sqrt(pmax(
          share[as.character(seq_along(lev))] *
            (1 - share[as.character(seq_along(lev))]),
          0
        ))
      } else {
        # δ_i between lev[i] and its neighbour toward the base, in level order;
        # (missing), off the chain, has the base as its neighbour (D28).
        prev <- s$levels[act_fused_toward_base(s$levels, s$base)]
        share_prev <- ifelse(
          prev == s$base,
          share["0"],
          share[as.character(match(prev, lev))]
        )
        unit[[j]] <- sqrt(share_prev + share[as.character(seq_along(lev))])
      }
    } else if (s$kind == "spline") {
      B <- s$block
      m <- colSums(w_null * B) / wsum
      sd_j <- sqrt(pmax(colSums(w_null * B^2) / wsum - m^2, 0))
      if (any(!is.finite(sd_j)) || any(sd_j <= 0)) {
        abort_data(sprintf(
          "a penalised spline term has a constant basis column: %s",
          s$name
        ))
      }
      unit[[j]] <- rep(sqrt(mean(sd_j^2)), s$df)
    } else {
      # inter: each estimated cell is a 0/1 column, as a nominal level
      share <- tapply(w_null, s$codes, sum) / wsum
      share[is.na(share)] <- 0
      pj <- share[as.character(seq_along(s$cells))]
      unit[[j]] <- sqrt(pmax(pj * (1 - pj), 0))
    }
  }
  list(unit = unit)
}

# For each non-base level of a fused term, the position of its neighbour
# toward the base: the next level along the chain, or for (missing), which is
# off the chain and always last, the base itself (D28, #41).
act_fused_toward_base <- function(levels, base) {
  p <- match(base, levels)
  q <- setdiff(seq_along(levels), p)
  nb <- ifelse(q > p, q - 1L, q + 1L)
  nb[levels[q] == "(missing)"] <- p
  nb
}

# Fused δ coding (D13) for one term: β of a non-base level is the sum of the
# δ on the path from the base to it in level order, so each δ is the
# difference between two adjacent levels whatever the base's position (#24).
# (missing) is a tree edge from the base: its δ is γ = β(missing) - β(base),
# and no band's path runs through it (D28, #41).
# Rows are β, columns δ, both over the non-base levels in level order.
act_fused_block <- function(levels, base) {
  p <- match(base, levels)
  pos <- setdiff(seq_along(levels), p)
  miss <- levels[pos] == "(missing)"
  B <- matrix(0L, length(pos), length(pos))
  for (i in seq_along(pos)) {
    q <- pos[i]
    if (miss[i]) {
      B[i, i] <- 1L
    } else {
      B[
        i,
        !miss & (if (q > p) pos > p & pos <= q else pos < p & pos >= q)
      ] <- 1L
    }
  }
  B
}

# TRUE for the δ columns of a fused term that lie below the base in level
# order; there δ = β(level) - β(next level up), so a monotone bound flips.
# NA for (missing), whose γ has no monotone bound (D28, #41).
act_fused_below_base <- function(levels, base) {
  q <- setdiff(seq_along(levels), match(base, levels))
  below <- q < match(base, levels)
  below[levels[q] == "(missing)"] <- NA
  below
}

# The split-coding map (D13): block-diagonal, one block per mapped term
# (fused δ coding; lower-triangular spline first differences when monotone).
act_map_matrix <- function(enc, mapped) {
  k <- enc$k
  M <- diag(k)
  for (j in which(mapped)) {
    w <- enc$widths[j]
    s <- enc$specs[[j]]
    L <- if (s$kind == "fused") {
      act_fused_block(s$levels, s$base)
    } else {
      matrix(as.integer(lower.tri(diag(w), diag = TRUE)), w, w)
    }
    M[
      (enc$offsets[j] + 1L):(enc$offsets[j] + w),
      (enc$offsets[j] + 1L):(enc$offsets[j] + w)
    ] <- L
  }
  M
}

#' Level groups of a fit
#'
#' For each [t_fused()] term, the adjacent level merges: a \eqn{\delta}{delta} set to zero by
#' the lasso is a `"lasso"` merge, a step held at zero by a monotone bound
#' is a `"constraint"` tie. Monotone [t_spline()] terms report coefficient
#' pairs tied by the bound. The two are shown apart because they mean
#' different things to a reviewer.
#'
#' Fused rows are in level order. `group` numbers the runs of adjacent
#' levels with equal coefficients; `type` says how a level relates to its
#' neighbour toward the base (`"base"` for the base itself).
#'
#' A missing value is the level `(missing)`, the last row. It is not on the
#' chain of adjacent levels: its step is the difference from the base,
#' which no monotone bound holds. With that step at zero it is in the base's
#' group, so a group is then not only a run of adjacent levels; otherwise
#' it is a group of its own, numbered after the runs.
#'
#' A declared level with no rows in the fit has `empty = TRUE` and the
#' coefficient and group of the level it joined (see [act_fit()]); the step
#' that joins it is typed `"empty"`, as the data, not the penalty, put the
#' two levels together.
#'
#' @param fit an [act_fit()] object.
#' @return A list with one data frame per [t_fused()] term and per
#'   [t_spline()] term with a `monotone` bound, in the formula's order, named
#'   by each term's label (its variable's expression as one line of text, as
#'   in the coefficient names), which is also the data frame's `term`
#'   column; an empty named list for a fit with neither. A
#'   fused term's has `term`, `level`, `coefficient`, `group`, `type` and
#'   `empty`. A monotone spline's has `term`, `index`, `coefficient`,
#'   `first_diff` (the step from the previous B-spline coefficient, the first
#'   from the dropped first coefficient, 0) and `type` (`"constraint"` where
#'   the bound holds the step at zero, else `"free"`).
#' @examples
#' fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20)
#' act_groups(fit)
#' @family fitting
#' @export
act_groups <- function(fit) {
  act_check_fit(fit, "act_groups()")
  # One table per fused or monotone-spline term, in formula order, named by
  # the term's label, its tables' `term` column (#95).
  out <- list()
  for (i in seq_along(fit$terms)) {
    g <- act_term_groups(fit$terms[[i]], fit$structure[[i]], fit$coefficients)
    if (!is.null(g)) out[[length(out) + 1L]] <- g
  }
  names(out) <- vapply(out, function(g) g$term[[1L]], character(1))
  out
}

# The label of each level's group in a fused term's refit (g from
# act_term_groups()): the group number in level order, and "(missing)" for
# a (missing) level in a group of its own, so that it stays off the chain
# when the refit keeps the term fused (D28, #78).
act_fused_group_labels <- function(g) {
  lab <- as.character(g$group)
  miss <- g$level == "(missing)" & g$group != g$group[g$type == "base"]
  lab[miss] <- "(missing)"
  lab
}

# A coefficient, step or first difference within this of zero is zero: the
# lasso has dropped it, merged two levels or a bound holds it. One value for
# the group tables, the refit's selected structure, the relativity tables
# and the tariff, so that they agree on every term; act_compare() calls two
# relativities equal within it, relative above 1 (#119).
act_zero_tol <- 1e-8

# The group table of one term of a fit, NULL for a term without one, taken
# by the term's position rather than its name (#76).
act_term_groups <- function(tm, st, coef) {
  if (tm$kind == "fused") {
    # Rows in level order (#24). Groups are runs of adjacent levels with a
    # zero difference; the type of a level is its δ, the step to its
    # neighbour toward the base. An empty level has the coefficient of the
    # level it joined (#36).
    label <- act_term_label(tm$f)
    est <- unname(act_join(st)[st$levels])
    beta_lev <- vapply(
      est,
      function(lv) {
        if (lv == st$base) 0 else coef[[paste0(label, " ", lv)]]
      },
      numeric(1)
    )
    tol <- act_zero_tol
    # (missing) is off the chain (D28, #41): the runs are the bands', and
    # (missing) is in the base's group when γ is zero, else its own.
    miss <- st$levels == "(missing)"
    grp <- integer(length(st$levels))
    grp[!miss] <- cumsum(c(1L, as.integer(abs(diff(beta_lev[!miss])) > tol)))
    p <- match(st$base, st$levels)
    if (any(miss)) {
      grp[miss] <- if (abs(beta_lev[miss]) <= tol) {
        grp[p]
      } else {
        max(grp[!miss]) + 1L
      }
    }
    nb <- seq_along(st$levels)
    nb[-p] <- act_fused_toward_base(st$levels, st$base)
    tied <- abs(beta_lev - beta_lev[nb]) <= tol
    # γ has no monotone bound, so a zero γ is the lasso's.
    type <- ifelse(
      tied,
      ifelse(tm$monotone == "none" | miss, "lasso", "constraint"),
      "free"
    )
    type[est == est[nb]] <- "empty" # held together by the empty-level rule
    type[p] <- "base"
    data.frame(
      term = label,
      level = st$levels,
      coefficient = unname(beta_lev),
      group = grp,
      type = type,
      empty = est != st$levels,
      stringsAsFactors = FALSE
    )
  } else if (tm$kind == "spline" && tm$monotone != "none") {
    # The bound holds every first difference of the full B-spline
    # coefficient vector, whose first (dropped) coefficient is 0 (#57).
    label <- act_term_label(tm$x)
    b <- coef[paste0(label, "[", seq_len(st$df), "]")]
    d1 <- diff(c(0, b))
    tol <- act_zero_tol
    tied <- abs(d1) <= tol
    data.frame(
      term = label,
      index = seq_along(b),
      coefficient = unname(b),
      first_diff = unname(d1),
      type = ifelse(tied, "constraint", "free"),
      stringsAsFactors = FALSE
    )
  }
}

#' Fit a penalised generalised linear model
#'
#' Fits a generalised linear model over terms built from [t_linear()],
#' [t_nominal()], [t_inter()], [t_fixed()], [t_fused()] and [t_spline()],
#' penalised by a lasso, a ridge or neither per term, by iteratively
#' reweighted least squares (IRLS). Each outer step passes over the rows
#' once to build the quadratic approximation of the deviance at the current
#' coefficients; the inner step minimises that quadratic plus the penalties
#' by coordinate descent, each coefficient held within its bounds (the
#' monotone and sign constraints), with no pass over the data; a line search
#' on the penalised deviance then takes the step. Fused levels and spline
#' smoothness are penalties on reparametrised coefficients, so every term is
#' solved by that one engine. With `lambda = 0` and no binding bound the fit
#' is the one [stats::glm()] gives for the corresponding stats family.
#'
#' A declared factor level with no kept rows (after rows with zero weight or
#' a non-finite offset are dropped) stays in the fit and is priced as
#' another level, by a fixed rule: an empty [t_fused()] level joins
#' the more exposed of its nearest levels with rows (exposure being the
#' prior weights, ties toward the base), and a run of empty levels joins
#' one of them together; an empty [t_nominal()] level or [t_inter()] cell
#' joins the base, relativity 1. The fit lists them in `empty_levels`,
#' [act_groups()], [act_relativities()] and [act_tariff()] flag them, and
#' [predict()] gives them the value of the level they joined. A `base =`
#' that names an empty level, or a factor term with fewer than two levels
#' with rows, is refused with `zuactglm_error_data`. In cross-validation a
#' level with rows that has none in a fold's training rows joins by the same
#' rule in that fold; a fold whose training rows lack a term's base is
#' refused.
#'
#' A missing value in a factor is a level of its own, `(missing)`, added
#' after the declared levels, which keep their order and include those
#' with no rows. In a [t_fused()] term it is off the chain of
#' adjacent levels: it joins the base, never a neighbouring band, when
#' its step is zero, when it has no kept rows, or in a cross-validation fold
#' whose training rows have no missing value.
#'
#' A numeric term with `na = "level"` follows the same rule: when every row
#' with a missing value is dropped, it has no indicator column, and a missing
#' value is priced with the term at 0 (a spline at its lower boundary knot,
#' a linear term at 0), relativity 1 for the term; `empty_levels` lists
#' `(missing)` for it. A cross-validation fold whose training rows have no
#' missing value holds the indicator at 0.
#'
#' The response must be finite and in the family's domain, checked as
#' [stats::glm()] checks it, by the family's own `initialize`: a negative
#' count for [poisson()], an amount of zero or less for [Gamma()] or
#' [inverse.gaussian()], a proportion outside \[0, 1\] for [binomial()],
#' a negative amount for [act_tweedie()], or a response a family cannot
#' start from, is refused with `zuactglm_error_data`. A two-column response
#' `cbind(successes, failures)` needs a binomial family and finite,
#' non-negative counts.
#'
#' Each control is checked before the data is read: a value of the wrong
#' type or length, `NA`, or outside its range (a count above
#' `.Machine$integer.max` included) is refused with `zuactglm_error_data`.
#' Counts written as doubles, `maxit = 50`, are taken as integers. The
#' option `zuactglm.batch_size` (rows per accumulation batch, 4096 by
#' default) is a whole number >= 1 too.
#'
#' Every iteration limit that runs out is an error, `zuactglm_error_converge`,
#' never a warning:
#' IRLS steps (`maxit`), coordinate-descent sweeps per inner step
#' (`inner_maxit`), and the line search when no step lowers the penalised
#' deviance. A step to a non-finite deviance, or to means outside the
#' family's domain (a negative Poisson mean under the identity link, a
#' probability above 1 under a log link), is halved, as [stats::glm()]
#' halves it; a fit whose steps never return to the domain, or that reaches
#' a non-finite coefficient, is `zuactglm_error_converge` too. A
#' [t_linear()] term that is zero on every kept row, or a [t_spline()]
#' basis column whose span holds no value, has nothing to estimate it from
#' and is refused with `zuactglm_error_data`; in a cross-validation fold
#' whose training rows have such a linear column, it is held at 0.
#'
#' @param formula terms of `t_*()` constructors, e.g.
#'   `y ~ t_linear(x) + t_nominal(f)`. The terms, their arguments and the
#'   response are evaluated in `data`, then in the formula's environment, as
#'   [stats::glm()] evaluates them; `offset`, `weights` and `group` in
#'   `data`, then in the caller's frame. [predict()] and [act_refit()] use the
#'   same environments.
#' @param family a stats family (`poisson()`, `gaussian()`, `binomial()`,
#'   `Gamma()`) or [act_tweedie()]. A Tweedie power of `NULL` is chosen by
#'   profile likelihood over a grid on (1, 2).
#' @param data data frame the terms and offset are evaluated in (a matrix is
#'   refused: convert it with [as.data.frame()]), or a function returning a
#'   data frame or a list of batches (data frames, or arrow record batches
#'   when zuarrow is installed), called once per read. It is not a generator
#'   called until it is exhausted: a function that returns a bare data frame
#'   is called a second time, and refused with `zuactglm_error_data` unless
#'   that second result is [identical()] to the first, so a source that
#'   yields one chunk per call is refused rather than fitted on its first
#'   chunk. [act_refit()], [act_relativities()]
#'   and [act_tariff()] call the function again, so it must yield the same
#'   rows each time. A factor column may carry only the levels its batch
#'   holds: the fit takes the level order consistent with every batch's.
#'   For an ordered factor that order must be fixed by the batches, or the
#'   fit is refused with `zuactglm_error_data`, so a batch should declare
#'   every level when no other batch orders them. Batches must have the
#'   same columns; a batch with others, or a source that fails, is refused
#'   with `zuactglm_error_data`.
#' @param offset offset on the link scale, e.g. `log(exposure)`.
#' @param weights prior weights, finite and non-negative: a negative or
#'   non-finite weight is refused with `zuactglm_error_data`, as
#'   [stats::glm()] refuses it. Rows with zero weight or a non-finite offset
#'   are dropped and counted in the fit. For a binomial response
#'   `cbind(successes, failures)` the trials multiply the prior weights, as
#'   in [stats::glm()], so a row with no trials is dropped too.
#' @param max_coef maximum number of coefficients, a whole number >= 1,
#'   counted after empty levels are removed; a larger model is refused with
#'   `zuactglm_error_size` once its terms' columns are counted, before any
#'   spline basis, Hessian or workspace of that size is allocated. The error
#'   names the three terms with the most coefficients, and its condition
#'   carries `coefficients`, `max_coef` and `terms`, every term's count,
#'   largest first.
#' @param lambda penalty level, one finite number >= 0; 0 (default) is the
#'   unpenalised fit, `"path"` fits the whole \eqn{\lambda}{lambda} path, `"cv"` selects \eqn{\lambda}{lambda} by
#'   grouped cross-validation (needs `group`). The path starts at \eqn{\lambda_{max}}{lambda_max}, the
#'   smallest \eqn{\lambda}{lambda} at which every lasso coefficient is zero: the largest
#'   gradient over the lasso coordinates, each divided by its multiplier
#'   (see `scale`), at the fit with those coordinates at zero and every
#'   other term fitted, an unpenalised term (or one of weight 0) freely, as
#'   `glmnet` fits its `penalty.factor = 0` columns, and a ridge term (a
#'   [t_spline()] by default) under its ridge at \eqn{\lambda_{max}}{lambda_max} itself, which a short
#'   search finds. A search that does not end is `zuactglm_error_converge`.
#'   A ridge never sets a coefficient to zero, so a model without a lasso term
#'   of positive weight (ridge terms only, a [t_spline()] included) has no
#'   \eqn{\lambda_{max}}{lambda_max}: its `"path"` or `"cv"` is refused with
#'   `zuactglm_error_data`, and it is fitted at a numeric `lambda`.
#' @param maxit maximum IRLS iterations, a whole number >= 1;
#'   non-convergence is `zuactglm_error_converge`.
#' @param tol convergence tolerance, a number > 0. IRLS has converged when
#'   the penalised deviance changes by less than `tol` relative, as
#'   `glm.fit()` tests its `epsilon`. Under a non-canonical link (Gamma,
#'   inverse Gaussian or [act_tweedie()] with the log link, for example),
#'   where IRLS converges linearly, the step must also move no coefficient
#'   by more than `1e-4 * sqrt(tol) + inner_tol` times the sum of its size
#'   and the smaller of 1 and the coefficient that moves the linear predictor
#'   by one (in IRLS-weighted root mean square): the deviance test
#'   alone stops such a fit about 1e-7 from the optimum. Under a canonical link IRLS is Newton's method and the
#'   deviance test is enough. The default puts unpenalised coefficients
#'   within 1e-8 relative of the maximum-likelihood ones for every family,
#'   closer than `glm()` at its own default `epsilon = 1e-8`.
#' @param inner_maxit maximum coordinate-descent sweeps per inner step, a
#'   whole number >= 1; a step that has not met `inner_tol` by then is
#'   `zuactglm_error_converge`.
#'   The limit guards against a stalled solve rather than setting the
#'   precision: correlated fused steps and spline columns need thousands of
#'   sweeps, each costing O(K^2) for K coefficients.
#' @param inner_tol coordinate-descent step tolerance, a number > 0,
#'   relative: an inner step has converged when no coefficient moves in a
#'   sweep by more than `inner_tol` times the sum of its size and the smaller
#'   of 1 and the coefficient that moves the linear predictor by one, measured
#'   against the intercept (\eqn{\sqrt{H_{11} / H_{jj}}}{sqrt(H_11 / H_jj)}
#'   in the inner system's curvature). A coefficient of a covariate on a
#'   wide or narrow scale is so held to the same precision whatever its
#'   units, and the intercept, factor levels, fused steps and spline
#'   columns to `inner_tol` times their size plus 1.
#' @param nlambda number of \eqn{\lambda}{lambda} values on the path, a whole number >= 1.
#' @param lambda.min.ratio smallest \eqn{\lambda}{lambda} as a fraction of \eqn{\lambda_{max}}{lambda_max} on the path, in
#'   (0, 1).
#' @param group group key for `lambda = "cv"`; all rows of a group land in
#'   one fold ([act_folds()]).
#' @param k number of folds for `lambda = "cv"`, a whole number >= 2. Every
#'   fold must hold kept rows: a group key with too few groups for `k` folds,
#'   which leaves a fold empty, is refused with `zuactglm_error_data`.
#' @param rule `"min"` (default) picks the \eqn{\lambda}{lambda} with minimum out-of-fold
#'   deviance, `"1se"` the largest within one standard error.
#' @param start optional starting coefficient vector (warm start), finite,
#'   one value per coefficient.
#' @param threads OpenMP worker threads for the C accumulation; defaults to
#'   the option `zuactglm.threads`, else the OpenMP maximum capped by
#'   `OMP_THREAD_LIMIT`, `_R_CHECK_LIMIT_CORES_` and forked children. Results
#'   are bit-identical at any thread count.
#' @param scale `TRUE` (default) or `FALSE`; anything else is refused with
#'   `zuactglm_error_data`. With `TRUE` a penalty acts on the standardised
#'   coefficient \eqn{u \beta}{u beta}, so that one \eqn{\lambda}{lambda} means the same on every term: the lasso
#'   multiplier is `lambda * weight * u` and a ridge's `lambda * weight * u^2`.
#'   `u` is a linear column's standard deviation under the intercept-only fit's IRLS weights;
#'   `sqrt(p * (1 - p))` for a nominal level or interaction cell holding the
#'   share p of those weights; `sqrt(p1 + p2)` for a fused step between
#'   levels with shares p1 and p2; and, for a spline, one scale for the term,
#'   the root mean of its basis columns' variances, its ridge being
#'   `lambda * weight * u^2` times the squared second differences of its
#'   coefficients. `FALSE` sets every `u` to 1, the multipliers then being
#'   `lambda * weight`, as `glmnet`'s `standardize = FALSE`. Either way the
#'   `u` are computed once on the whole data, held fixed across
#'   cross-validation folds, and stored in `scale_weights`.
#' @return An `act_fit` object, a list whose fields include:
#'   \describe{
#'     \item{`coefficients`}{the named coefficient vector, the intercept
#'       first, then each term's columns in formula order;}
#'     \item{`lambda`}{the penalty level of `coefficients`: the `lambda`
#'       given, the one cross-validation chose under `"cv"`, or the path's
#'       smallest under `"path"`;}
#'     \item{`family`}{the family fitted (under `act_tweedie(NULL)` the
#'       Tweedie family at the chosen power);}
#'     \item{`nobs`}{the number of rows kept, after the dropped ones;}
#'     \item{`n_iter`}{the IRLS iterations of the final fit;}
#'     \item{`threads`}{the worker threads the fit resolved and ran on;}
#'     \item{`deviance`}{the model's deviance at the fit's coefficients, as
#'       [stats::glm()] reports it;}
#'     \item{`tweedie`}{present only under `act_tweedie(NULL)`: the chosen
#'       `power`, the `grid` of powers tried and their profile `loglik`;}
#'     \item{`path`}{under `"path"` or `"cv"`, the path's `lambda`,
#'       `deviance`, `objective` and `coefficients` (one column per
#'       \eqn{\lambda}{lambda}), as [act_path()] returns them; else `NULL`;}
#'     \item{`cv`}{under `"cv"`, a data frame of each \eqn{\lambda}{lambda}'s
#'       out-of-fold `deviance`, its `se` and the per-`fold` deviances; else
#'       absent or `NULL`.}
#'   }
#'   Its `objective` is the penalised objective the fit minimises, the
#'   deviance plus twice the penalty (the deviance itself when nothing is
#'   penalised). Its `empty_levels` lists,
#'   per factor term, the declared levels (interaction cells) that had no
#'   rows, and per numeric term with missing values `(missing)` when no kept
#'   row had one; `dropped` counts the rows dropped. `scale` and
#'   `scale_weights` record the penalty's scaling, and `lasso` and `ridge`
#'   the multipliers at the fit's \eqn{\lambda}{lambda}, one per solver coordinate (the steps of a
#'   fused term).
#'
#'   The fit keeps the environment it was called from (`call_env`), as well
#'   as the formula's, which [stats::glm()] keeps too: [act_refit()],
#'   [act_relativities()] and [act_tariff()] evaluate the call's `data`,
#'   `offset` and `weights` there again, and [predict()] the terms in the
#'   formula's. The global environment is saved as a reference, but
#'   [saveRDS()] of a fit made inside a function writes that function's
#'   frame with it, every object in it included (a 500-row fit beside a
#'   vector of 5e6 doubles writes 40 MB). Fit at top level, or remove large
#'   objects from the frame, before saving such a fit.
#' @examples
#' # Unpenalised: the fit stats::glm() gives
#' fit <- act_fit(claims ~ t_nominal(region) + t_linear(bonus_malus),
#'   family = poisson(), offset = log(exposure), data = policies)
#' fit$coefficients
#'
#' # Penalised, with the penalty chosen by cross-validation grouped by policy
#' fit <- act_fit(
#'   claims ~ t_fused(driver_age, monotone = "decreasing") +
#'     t_nominal(region, penalty = "lasso") + t_linear(bonus_malus),
#'   family = poisson(), offset = log(exposure), data = policies,
#'   lambda = "cv", group = policy_id, k = 3, nlambda = 5
#' )
#' fit$lambda
#' @family fitting
#' @export
act_fit <- function(
  formula,
  family = stats::gaussian(),
  data,
  offset = NULL,
  weights = NULL,
  max_coef = 4000,
  lambda = 0,
  maxit = 100,
  tol = 1e-12,
  inner_maxit = 100000L,
  inner_tol = 1e-12,
  nlambda = 100L,
  lambda.min.ratio = 0.01,
  group = NULL,
  k = 10L,
  rule = c("min", "1se"),
  start = NULL,
  threads = NULL,
  scale = TRUE
) {
  family <- act_family(family)
  # The controls, checked before anything is read (#82); a count written as
  # a double is its integer.
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    abort_data("formula must be a two-sided formula, response ~ terms")
  }
  rule <- act_check_choice(rule, c("min", "1se"), "rule")
  maxit <- act_check_count(maxit, "maxit")
  inner_maxit <- act_check_count(inner_maxit, "inner_maxit")
  max_coef <- act_check_count(max_coef, "max_coef")
  nlambda <- act_check_count(nlambda, "nlambda")
  k <- act_check_count(k, "k", 2L)
  tol <- act_check_real(tol, "tol", "> 0", 0, lower_open = TRUE)
  inner_tol <- act_check_real(
    inner_tol,
    "inner_tol",
    "> 0",
    0,
    lower_open = TRUE
  )
  lambda.min.ratio <- act_check_real(
    lambda.min.ratio,
    "lambda.min.ratio",
    "in (0, 1)",
    0,
    1,
    lower_open = TRUE,
    upper_open = TRUE
  )
  lambda_scalar <- is.numeric(lambda) && length(lambda) == 1L
  if (
    !lambda_scalar &&
      !(is.character(lambda) &&
        length(lambda) == 1L &&
        lambda %in% c("path", "cv"))
  ) {
    abort_data("lambda must be one non-negative number, \"path\" or \"cv\"")
  }
  if (lambda_scalar) {
    lambda <- act_check_real(lambda, "lambda", ">= 0", 0)
  }
  if (!is.null(start) && (!is.numeric(start) || any(!is.finite(start)))) {
    abort_data("start must be a vector of finite numbers, one per coefficient")
  }
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) {
    abort_data("scale must be TRUE or FALSE")
  }
  batch_size <- act_check_count(
    getOption("zuactglm.batch_size", 4096L),
    "the option zuactglm.batch_size"
  )
  if (is.function(data)) {
    data <- act_collect_batches(data)
  }
  # A numeric matrix cannot hold the factors most terms need (D43, #85).
  if (!is.data.frame(data)) {
    abort_data(paste(
      "data must be a data frame or a function returning a data frame",
      "or a list of batches, called once per read;",
      "use as.data.frame() for a matrix"
    ))
  }
  # The terms and the response are evaluated in the formula's environment,
  # as glm() evaluates them (#75); the call's own arguments (offset, weights,
  # group, data) in the caller's frame, where they were written.
  caller <- parent.frame()
  env <- act_formula_env(formula, caller)
  terms <- act_parse_terms(formula, env)
  n <- nrow(data)
  y <- act_eval(formula[[2]], data, env, "the response")
  weights_call <- substitute(weights)
  offset_call <- substitute(offset)
  offset <- act_offset(offset_call, data, caller, n)
  if (is.null(weights_call)) {
    weights <- rep(1, n)
  } else {
    weights <- act_prior_weights(
      act_eval(weights_call, data, caller, "the weights"),
      n
    )
  }
  # A cbind() response's trials are multiplied into the prior weights (#59).
  resp <- act_response(y, weights, family)
  y <- resp$y
  weights <- resp$weights
  group_call <- substitute(group)
  group_vec <- if (is.null(group_call)) {
    NULL
  } else {
    g <- act_eval(group_call, data, caller, "the group key")
    if (length(g) != n) {
      abort_data("group must be one key per row")
    }
    g
  }

  # A Tweedie power of NULL is chosen by profile likelihood over a grid on
  # (1, 2); the grid and the chosen value are stored in the fit (D9).
  tweedie <- NULL
  if (identical(family$family, "Tweedie") && is.null(family$power)) {
    grid <- seq(1.1, 1.9, by = 0.1)
    lls <- vapply(
      grid,
      function(p) {
        f <- act_engine(
          terms,
          act_tweedie(p),
          y,
          data,
          offset,
          weights,
          env,
          lambda = 0,
          max_coef = max_coef,
          maxit = maxit,
          tol = tol,
          inner_maxit = inner_maxit,
          inner_tol = inner_tol,
          threads = threads,
          batch_size = batch_size,
          scale = scale
        )
        # The fit's own means on its kept rows (#69): its terms, the fixed
        # ones included, and the offset (#43).
        enc <- act_encode(f$terms, f$structure, data, env, offset, weights)
        keep <- enc$keep
        mu <- f$family$linkinv(act_eta(enc, f$coefficients, offset[keep]))
        act_tweedie_profile_ll(
          y[keep],
          mu,
          p,
          weights[keep],
          length(f$coefficients)
        )
      },
      numeric(1)
    )
    if (!any(is.finite(lls))) {
      abort_data(
        "the Tweedie profile log-likelihood is not finite at any power of the grid"
      )
    }
    best <- grid[which.max(replace(lls, !is.finite(lls), -Inf))]
    tweedie <- list(power = best, grid = grid, loglik = lls)
    family <- act_tweedie(best)
  }

  fit <- act_engine(
    terms,
    family,
    y,
    data,
    offset,
    weights,
    env,
    lambda = lambda,
    max_coef = max_coef,
    maxit = maxit,
    tol = tol,
    inner_maxit = inner_maxit,
    inner_tol = inner_tol,
    nlambda = nlambda,
    lambda.min.ratio = lambda.min.ratio,
    group = group_vec,
    nfolds = k,
    rule = rule,
    start = start,
    threads = threads,
    batch_size = batch_size,
    scale = scale,
    call = match.call(),
    call_env = caller
  )
  fit$tweedie <- tweedie
  fit$formula <- formula # the evaluated formula, even when passed as a variable
  fit
}
