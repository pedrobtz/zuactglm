abort_zuactglm <- function(subclass, message, ..., call = NULL) {
  stop(errorCondition(
    message,
    ...,
    class = c(subclass, "zuactglm_error"),
    call = call
  ))
}

abort_data <- function(message, ..., call = NULL) {
  abort_zuactglm("zuactglm_error_data", message, ..., call = call)
}

abort_size <- function(message, ..., call = NULL) {
  abort_zuactglm("zuactglm_error_size", message, ..., call = call)
}

abort_converge <- function(message, ..., call = NULL) {
  abort_zuactglm("zuactglm_error_converge", message, ..., call = call)
}
