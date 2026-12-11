# Term constructors. Each returns a small structure act_fit() reads; the
# penalty kinds beyond "none" arrive with the penalised solver (stage 3).

#' A linear term
#'
#' @param x numeric variable, evaluated in `data`.
#' @param penalty `"none"`, `"lasso"` or `"ridge"`.
#' @param weight penalty multiplier for the term.
#' @param na `"error"` (default) refuses missing values; `"level"` adds an
#'   indicator column for them.
#' @param bound `"none"` (default), `"positive"` (coefficient >= 0) or
#'   `"negative"` (coefficient <= 0).
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @export
t_linear <- function(x, penalty = "none", weight = 1, na = c("error", "level"),
                       bound = c("none", "positive", "negative")) {
  na <- match.arg(na)
  bound <- match.arg(bound)
  structure(list(kind = "linear", x = substitute(x), penalty = penalty,
                 weight = weight, na = na, bound = bound),
            class = "act_term")
}

#' A nominal (unordered) factor term
#'
#' @param f factor, evaluated in `data`. Missing values become a
#'   `(missing)` level.
#' @param penalty `"none"` in v0.1.0's unpenalised path.
#' @param weight penalty multiplier for the term.
#' @param base base level; the most-exposed level by default.
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @export
t_nominal <- function(f, penalty = "none", weight = 1, base = NULL) {
  structure(list(kind = "nominal", f = substitute(f), penalty = penalty,
                 weight = weight, base = base),
            class = "act_term")
}

#' An interaction of two factors
#'
#' @param f,g factors, evaluated in `data`. Missing values become a
#'   `(missing)` level.
#' @param penalty `"none"` in v0.1.0's unpenalised path.
#' @param weight penalty multiplier for the term.
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @export
t_inter <- function(f, g, penalty = "none", weight = 1) {
  structure(list(kind = "inter", f = substitute(f), g = substitute(g),
                 penalty = penalty, weight = weight),
            class = "act_term")
}

#' A fixed term: relativities set outside the model
#'
#' @param f factor, evaluated in `data`.
#' @param relativities named numeric vector of relativities per level of `f`.
#' @return An `act_term` object for use inside `act_fit()` formulas. Enters
#'   the model as an offset, never as estimated columns.
#' @export
t_fixed <- function(f, relativities) {
  structure(list(kind = "fixed", f = substitute(f), relativities = relativities),
            class = "act_term")
}
