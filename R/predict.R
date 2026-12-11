#' Predict from an act_fit model
#'
#' @param object an `act_fit` object.
#' @param newdata data frame with the same variables as the fit. Factor
#'   levels unseen in the fit are refused with `zuactglm_error_data`.
#' @param type `"link"` (default) or `"response"`.
#' @param ... unused.
#' @return Numeric vector of predictions, one per row of `newdata`.
#' @export
predict.act_fit <- function(object, newdata, type = c("link", "response"), ...) {
  type <- match.arg(type)
  if (!is.data.frame(newdata)) abort_data("newdata must be a data frame")
  n <- nrow(newdata)
  enc <- act_encode(object$terms, object$structure, newdata, parent.frame(),
                    rep(0, n), rep(1, n))
  if (enc$k != length(object$coefficients))
    abort_data("newdata does not match the fit's terms")
  eta <- act_eta(enc, object$coefficients, rep(0, n), include_fixed = FALSE)
  if (type == "response") object$family$linkinv(eta) else eta
}
