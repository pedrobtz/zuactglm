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

# Validators for act_fit()'s controls and the term arguments (#82): each
# refuses a value outside its range with zuactglm_error_data, naming the
# argument, before any of it reaches the engine or C.

# One whole number from lower to .Machine$integer.max, returned as an
# integer, so that a count written 50 is the count 50L.
act_check_count <- function(x, name, lower = 1L) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.finite(x) ||
      x != trunc(x) ||
      x < lower ||
      x > .Machine$integer.max
  ) {
    abort_data(sprintf(
      "%s must be one whole number from %d to %d",
      name,
      lower,
      .Machine$integer.max
    ))
  }
  as.integer(x)
}

# One finite number between lower and upper, each end open or closed; range
# says which in the message.
act_check_real <- function(
  x,
  name,
  range,
  lower = -Inf,
  upper = Inf,
  lower_open = FALSE,
  upper_open = FALSE
) {
  ok <- is.numeric(x) &&
    length(x) == 1L &&
    is.finite(x) &&
    (if (lower_open) x > lower else x >= lower) &&
    (if (upper_open) x < upper else x <= upper)
  if (!ok) {
    abort_data(sprintf("%s must be one finite number %s", name, range))
  }
  as.double(x)
}

# One of choices, taken as match.arg() takes it: the whole vector of choices
# (an argument left at its default) is the first, and a unique partial match
# is its choice.
act_check_choice <- function(x, choices, name) {
  if (identical(x, choices)) {
    return(choices[1L])
  }
  i <- if (is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)) {
    pmatch(x, choices)
  } else {
    NA_integer_
  }
  if (is.na(i)) {
    abort_data(sprintf(
      "%s must be one of %s",
      name,
      paste0("\"", choices, "\"", collapse = ", ")
    ))
  }
  choices[i]
}

# The fit argument of an exported function: an act_fit object, else a data
# error naming the function, fun ("act_groups()"), and what it needs.
act_check_fit <- function(fit, fun, what = "an act_fit object") {
  if (!inherits(fit, "act_fit")) {
    abort_data(sprintf("%s needs %s", fun, what))
  }
  invisible(fit)
}

# A factor term's base: NULL for the default, else one level name.
act_check_base <- function(base) {
  if (is.null(base)) {
    return(NULL)
  }
  if (
    !(is.character(base) || is.numeric(base) || is.factor(base)) ||
      length(base) != 1L ||
      is.na(base)
  ) {
    abort_data("base must be NULL or one level name")
  }
  as.character(base)
}
