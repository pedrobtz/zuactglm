#' @section Errors:
#' Catch `zuactglm_error` to handle any package error. Its subclasses are
#' `zuactglm_error_data` for invalid data, `zuactglm_error_size` for size
#' limits, and `zuactglm_error_converge` for failed convergence.
#' @keywords internal
#' @useDynLib zuactglm, .registration = TRUE, .fixes = "C_"
"_PACKAGE"
