# Term constructors. Each returns a small structure act_fit() reads, and
# refuses an argument outside its range with zuactglm_error_data (#82).

# A term's penalty multiplier: one finite number >= 0; 0 leaves the term
# unpenalised (#77).
act_check_weight <- function(weight) act_check_real(weight, "weight", ">= 0", 0)

#' A linear term
#'
#' @param x numeric variable, evaluated in `data`.
#' @param penalty `"none"` (default), `"lasso"` or `"ridge"`: one of them, a
#'   mix of the two is not offered. Both act on the standardised coefficient
#'   unless [act_fit()] says `scale = FALSE`.
#' @param weight penalty multiplier for the term: one finite number >= 0,
#'   0 leaving the term unpenalised.
#' @param na `"error"` (default) refuses missing values; `"level"` adds an
#'   indicator column for them when the fit's data has one, priced for every
#'   later missing value; the term's own column takes such a row as 0.
#' @param bound `"none"` (default), `"positive"` (coefficient >= 0) or
#'   `"negative"` (coefficient <= 0).
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @examples
#' fit <- act_fit(claims ~ t_linear(bonus_malus), family = poisson(),
#'   offset = log(exposure), data = policies)
#' fit$coefficients
#' @export
t_linear <- function(x, penalty = "none", weight = 1, na = c("error", "level"),
                       bound = c("none", "positive", "negative")) {
  penalty <- act_check_choice(penalty, c("none", "lasso", "ridge"), "penalty")
  weight <- act_check_weight(weight)
  na <- act_check_choice(na, c("error", "level"), "na")
  bound <- act_check_choice(bound, c("none", "positive", "negative"), "bound")
  structure(list(kind = "linear", x = substitute(x), penalty = penalty,
                 weight = weight, na = na, bound = bound),
            class = "act_term")
}

#' A nominal (unordered) factor term
#'
#' @param f factor, evaluated in `data`. Missing values become a
#'   `(missing)` level, an ordinary level placed after the declared ones.
#' @param penalty `"none"` (default), `"lasso"` or `"ridge"`, towards the
#'   base: one of them, a mix of the two is not offered. Both act on the
#'   standardised coefficient unless [act_fit()] says `scale = FALSE`.
#' @param weight penalty multiplier for the term: one finite number >= 0,
#'   0 leaving the term unpenalised.
#' @param base base level; the most-exposed level other than `(missing)` by
#'   default. It must have rows in the fit.
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @examples
#' # The lasso merges regions with the base, north
#' fit <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20)
#' fit$coefficients
#' @export
t_nominal <- function(f, penalty = "none", weight = 1, base = NULL) {
  penalty <- act_check_choice(penalty, c("none", "lasso", "ridge"), "penalty")
  structure(list(kind = "nominal", f = substitute(f), penalty = penalty,
                 weight = act_check_weight(weight), base = act_check_base(base)),
            class = "act_term")
}

#' An interaction of two factors
#'
#' @param f,g factors, evaluated in `data`. Missing values become a
#'   `(missing)` level.
#' @param penalty `"none"` (default), `"lasso"` or `"ridge"`, towards the
#'   base: one of them, a mix of the two is not offered. Both act on the
#'   standardised coefficient unless [act_fit()] says `scale = FALSE`.
#' @param weight penalty multiplier for the term: one finite number >= 0,
#'   0 leaving the term unpenalised.
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @examples
#' fit <- act_fit(claims ~ t_inter(region, driver_age, penalty = "ridge"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 5)
#' head(fit$coefficients)
#' @export
t_inter <- function(f, g, penalty = "none", weight = 1) {
  penalty <- act_check_choice(penalty, c("none", "lasso", "ridge"), "penalty")
  structure(list(kind = "inter", f = substitute(f), g = substitute(g),
                 penalty = penalty, weight = act_check_weight(weight)),
            class = "act_term")
}

#' A fixed term: relativities set outside the model
#'
#' @param f factor, evaluated in `data`. Missing values become a
#'   `(missing)` level.
#' @param relativities named numeric vector of positive, finite relativities,
#'   one for every level of `f` (and for `(missing)` when `f` has missing
#'   values).
#' @return An `act_term` object for use inside `act_fit()` formulas. Enters
#'   the model as an offset of `log(relativities)`, never as estimated
#'   columns, so it adds no coefficient and no penalty. [predict.act_fit()]
#'   includes its relativities, as they are a rating factor of the tariff.
#' @examples
#' # Region relativities set from outside the model
#' region_rel <- c(north = 1, south = 1, east = 1.3, west = 1,
#'   central = 0.75, islands = 1)
#' fit <- act_fit(claims ~ t_fixed(region, region_rel) + t_linear(bonus_malus),
#'   family = poisson(), offset = log(exposure), data = policies)
#' fit$coefficients
#' @export
t_fixed <- function(f, relativities) {
  structure(list(kind = "fixed", f = substitute(f), relativities = relativities),
            class = "act_term")
}

#' A fused (ordered) factor term
#'
#' Adjacent levels in level order are coded as cumulative differences \eqn{\delta}{delta},
#' so a lasso penalty on \eqn{\delta}{delta} merges adjacent levels: a step set to zero
#' gives the two levels one relativity.
#'
#' A missing value is not a value of the order. It becomes a `(missing)`
#' level placed after the declared levels but kept out of the chain of
#' adjacent levels: its own step \eqn{\gamma}{gamma}, the difference from the base, is
#' lassoed like the other steps, so `(missing)` merges with the base or with
#' no level, and no monotone bound applies to it. When the fit's data has no
#' missing value, `(missing)` is not a level of the fit and [predict()]
#' refuses a missing value with `zuactglm_error_data`.
#'
#' @param f ordered factor, evaluated in `data`, whose declared levels and
#'   their order are kept (an unordered factor is taken in its level order).
#'   A character vector, which declares no order, is refused with
#'   `zuactglm_error_data` (`factor()` would sort it alphabetically, so
#'   `"5-10"` would follow `"20-30"`); [predict()] reads one against the
#'   fit's levels. Missing values become a `(missing)` level.
#' @param monotone `"none"` (default), `"increasing"` (\eqn{\delta \ge 0}{delta >= 0}) or
#'   `"decreasing"` (\eqn{\delta \le 0}{delta <= 0}).
#' @param penalty `"lasso"` (default) or `"none"`; the lasso is on the
#'   steps \eqn{\delta}{delta}, each scaled by its two levels' shares unless [act_fit()] says
#'   `scale = FALSE`.
#' @param weight penalty multiplier for the term: one finite number >= 0,
#'   0 leaving the term unpenalised.
#' @param base base level; the most-exposed level other than `(missing)` by
#'   default. It must have rows in the fit, and cannot be `(missing)`.
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @examples
#' fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 20)
#' act_groups(fit)
#' @export
t_fused <- function(f, monotone = c("none", "increasing", "decreasing"),
                    penalty = c("lasso", "none"), weight = 1, base = NULL) {
  monotone <- act_check_choice(monotone, c("none", "increasing", "decreasing"), "monotone")
  penalty <- act_check_choice(penalty, c("lasso", "none"), "penalty")
  structure(list(kind = "fused", f = substitute(f), monotone = monotone,
                 penalty = penalty, weight = act_check_weight(weight),
                 base = act_check_base(base)),
            class = "act_term")
}

#' A P-spline term on a numeric variable
#'
#' A cubic B-spline basis (default knots at quantiles) with a
#' second-difference ridge penalty on the B-spline coefficients. The first
#' basis column is dropped, its coefficient 0, as the basis sums to one and
#' the intercept carries the level. The ridge is scaled for the whole term
#' by the mean variance of its basis columns in the fit's data, so that one
#' `lambda` means a similar strength on every spline, unless [act_fit()] says
#' `scale = FALSE`.
#'
#' Beyond the boundary knots the curve is held at its value at the nearer
#' one: [predict()] prices a value above the fit's range as the range's
#' maximum and one below it as its minimum, so a monotone curve stays
#' monotone.
#'
#' @param x numeric variable, evaluated in `data`.
#' @param df number of B-spline basis columns (>= 4).
#' @param monotone `"none"` (default), `"increasing"` or `"decreasing"` on
#'   the fitted curve (first differences of the coefficients bounded).
#' @param penalty `"ridge"` (default) or `"none"`.
#' @param weight penalty multiplier for the term: one finite number >= 0,
#'   0 leaving the term unpenalised.
#' @param knots optional full knot vector passed to
#'   `splines::splineDesign()`, finite and taken in sorted order; the default
#'   places the boundary knots at the range of the fit's values and the
#'   interior knots at their quantiles. Those knots must be distinct: values
#'   tied on too few points for `df` (most of them 0, say) repeat a
#'   quantile, and the fit is refused with `zuactglm_error_data`, naming the
#'   term; a smaller `df` or `knots =` fits it. Every value of the fit must
#'   lie within the boundary knots, or the fit is refused with
#'   `zuactglm_error_data`.
#' @param na `"error"` (default) refuses missing values; `"level"` adds an
#'   indicator column for them when the fit's data has one, priced for every
#'   later missing value. The knots come from the observed values, and a
#'   missing value is placed at the lower boundary knot, where the curve is
#'   0, so the indicator is the whole of its effect.
#' @return An `act_term` object for use inside `act_fit()` formulas.
#' @examples
#' fit <- act_fit(claims ~ t_spline(vehicle_age, monotone = "decreasing"),
#'   family = poisson(), offset = log(exposure), data = policies, lambda = 1)
#' fit$coefficients
#' @export
t_spline <- function(x, df = 5, monotone = c("none", "increasing", "decreasing"),
                     penalty = c("ridge", "none"), weight = 1, knots = NULL,
                     na = c("error", "level")) {
  monotone <- act_check_choice(monotone, c("none", "increasing", "decreasing"), "monotone")
  penalty <- act_check_choice(penalty, c("ridge", "none"), "penalty")
  na <- act_check_choice(na, c("error", "level"), "na")
  weight <- act_check_weight(weight)
  if (!is.numeric(df) || length(df) != 1 || !is.finite(df) || df < 4 ||
      df != trunc(df) || df > .Machine$integer.max)
    abort_data("df must be one integer >= 4")
  structure(list(kind = "spline", x = substitute(x), df = as.integer(df),
                 monotone = monotone, penalty = penalty, weight = weight,
                 knots = knots, na = na),
            class = "act_term")
}
