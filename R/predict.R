#' Predict from an `act_fit` model
#'
#' @param object an `act_fit` object.
#' @param newdata data frame with the same variables as the fit. Factor
#'   levels unseen in the fit are refused with `zuactglm_error_data`; a
#'   declared level that had no rows in the fit is predicted as the level it
#'   joined (see [act_fit()]). A numeric term with `na = "level"` keeps the
#'   fit's missing-value indicator whether or not `newdata` has a missing
#'   value, and a missing value of a term whose fit had none is refused. A
#'   column a term reads that `newdata` lacks is refused with
#'   `zuactglm_error_data` naming the term; zero rows give `numeric(0)`.
#' @param type `"link"` (default), `"response"` or `"relativity"`. The
#'   relativity scale is the response prediction divided by the base rate
#'   `exp(intercept)`, so a rate is the base rate times the product of the
#'   term relativities. It needs a log link: under another link the
#'   ratio is not a product of relativities, and `"relativity"` is refused
#'   with `zuactglm_error_data`; `"link"` and `"response"` serve every
#'   link.
#'
#'   The prediction is the rate per unit exposure: the call's `offset` is left
#'   out, but a [t_fixed()] term is a rating factor of the tariff, so its
#'   relativities are included in every type (`"link"` adds their logs,
#'   `"relativity"` includes the fixed factor's relativity).
#' @param ... unused.
#' @return Numeric vector of predictions, one per row of `newdata`.
#' @examples
#' fit <- act_fit(claims ~ t_nominal(region) + t_linear(bonus_malus),
#'   family = poisson(), offset = log(exposure), data = policies)
#' new <- head(policies)
#' predict(fit, new, type = "response")
#' predict(fit, new, type = "relativity")
#' @family fitting
#' @export
predict.act_fit <- function(
  object,
  newdata,
  type = c("link", "response", "relativity"),
  ...
) {
  type <- act_check_choice(type, c("link", "response", "relativity"), "type")
  if (type == "relativity") {
    act_need_log_link(object, "predict(type = \"relativity\")")
  }
  if (!is.data.frame(newdata)) {
    abort_data("newdata must be a data frame")
  }
  n <- nrow(newdata)
  # The terms are evaluated in the formula's environment, as in the fit (#75).
  enc <- act_encode(
    object$terms,
    object$structure,
    newdata,
    act_formula_env(object$formula, parent.frame()),
    rep(0, n),
    rep(1, n)
  )
  # The columns are the fit's by name, not only by count (#58).
  if (
    !identical(
      act_coef_names(object$terms, enc$structure),
      names(object$coefficients)
    )
  ) {
    abort_data("newdata does not match the fit's terms")
  }
  eta <- act_eta(enc, object$coefficients, rep(0, n), include_fixed = TRUE)
  if (type == "link") {
    return(eta)
  }
  mu <- object$family$linkinv(eta)
  if (type == "response") {
    return(mu)
  }
  mu / object$family$linkinv(object$coefficients[["(Intercept)"]])
}
