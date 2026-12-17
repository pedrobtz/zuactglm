#' The Tweedie family
#'
#' A Tweedie exponential dispersion model with fixed power `power` in
#' (1, 2) and log link, as in `statmod::tweedie`. A `power` left `NULL` is
#' estimated by profile likelihood over a grid on (1, 2): at each
#' power the log-likelihood of the fit's kept rows under the Tweedie
#' density, the compound Poisson-gamma distribution with the fitted means,
#' with the dispersion \eqn{\phi}{phi} estimated by Pearson's statistic (a row of prior
#' weight w has \eqn{\phi / w}{phi / w}). The fit stores the grid, these log-likelihoods and
#' the chosen power in `fit$tweedie`; a grid with no finite log-likelihood
#' is refused with `zuactglm_error_data`.
#'
#' @param power Tweedie power p in (1, 2), or `NULL` to estimate it.
#' @return A family object in `stats::family` shape.
#' @examples
#' act_tweedie(1.5)
#' fit <- act_fit(claims ~ t_linear(bonus_malus), family = act_tweedie(1.5),
#'   offset = log(exposure), data = policies)
#' fit$coefficients
#' @family fitting
#' @export
act_tweedie <- function(power = NULL) {
  if (
    !is.null(power) &&
      (length(power) != 1 || !is.finite(power) || power <= 1 || power >= 2)
  ) {
    abort_data("act_tweedie() needs one power in (1, 2)")
  }
  structure(
    list(
      family = "Tweedie",
      power = power,
      link = "log",
      linkfun = function(mu) log(mu),
      linkinv = function(eta) exp(eta),
      variance = function(mu) mu^power,
      mu.eta = function(eta) exp(eta),
      dev.resids = function(y, mu, wt) {
        ifelse(
          y == 0,
          2 * wt * mu^(2 - power) / (2 - power),
          2 *
            wt *
            (y^(2 - power) /
              ((1 - power) * (2 - power)) -
              y * mu^(1 - power) / (1 - power) +
              mu^(2 - power) / (2 - power))
        )
      },
      validmu = function(mu) all(is.finite(mu) & mu > 0),
      aic = function(y, n, mu, wt, dev) {
        -2 *
          sum(
            wt *
              (y^(2 - power) /
                ((1 - power) * (2 - power)) -
                y * mu^(1 - power) / (1 - power) +
                mu^(2 - power) / (2 - power))
          )
      },
      initialize = quote({
        # The response is a non-negative amount (#83). 1 < power < 2 has a point
        # mass at zero; positive y start at y.
        if (any(y < 0)) {
          stop("negative values not allowed for the 'Tweedie' family")
        }
        mustart <- ifelse(y > 0, y, 0.1)
      })
    ),
    class = "family"
  )
}

# Whether the link is canonical, up to an affine map of the natural
# parameter: then d mu / d eta is proportional to the variance function, the
# IRLS weights are the observed information and IRLS is Newton's method,
# which converges quadratically (D47, #123). Tested at three means that every
# supported family and link accepts.
act_canonical_link <- function(family) {
  mu <- c(0.2, 0.5, 0.7)
  r <- tryCatch(
    family$mu.eta(family$linkfun(mu)) / family$variance(mu),
    error = function(e) NA_real_
  )
  length(r) == 3L &&
    all(is.finite(r)) &&
    r[1L] != 0 &&
    all(abs(r - r[1L]) <= 1e-10 * abs(r[1L]))
}

# Accept a stats family object, requiring a link we implement.
act_family <- function(family) {
  if (!inherits(family, "family")) {
    abort_data("family must be a stats family or act_tweedie()")
  }
  supported <- c("log", "identity", "inverse", "1/mu^2", "logit")
  if (!family$link %in% supported) {
    abort_data(sprintf("unsupported link '%s'", family$link))
  }
  family
}

# The families whose IRLS quantities the C code forms exactly as their R
# functions do (#39): 1 for poisson() and 2 for Gamma(), each with the log
# link and the functions stats gives them. NULL for any other family, which
# keeps its own R functions.
act_family_code <- function(family) {
  if (!identical(family$link, "log")) {
    return(NULL)
  }
  ref <- switch(
    family$family,
    poisson = stats::poisson(),
    Gamma = stats::Gamma(link = "log")
  )
  if (is.null(ref)) {
    return(NULL)
  }
  same <- function(f) {
    is.function(family[[f]]) &&
      identical(formals(family[[f]]), formals(ref[[f]])) &&
      identical(body(family[[f]]), body(ref[[f]]))
  }
  if (
    !all(vapply(
      c("linkinv", "mu.eta", "variance", "dev.resids"),
      same,
      logical(1)
    ))
  ) {
    return(NULL)
  }
  if (identical(family$family, "poisson")) 1L else 2L
}
