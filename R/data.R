#' A simulated motor portfolio with known bands
#'
#' A synthetic stand-in for the freMTPL2 claim-frequency data. The real data
#' cannot ship with the package (D17). Claim counts are drawn from a Poisson
#' model whose bands are known, so a fit can be checked against the truth. The
#' data set is used by the vignette and the examples, and by a test that a
#' fit recovers its structure.
#'
#' The true claim frequency is 0.3 claims per policy-year, multiplied by:
#'
#' * `driver_age`: 2.0 for `18-20` and `21-23`; 1.5 for `24-26` and `27-29`;
#'   1.0 from `30-34` to `45-49`; 0.7 from `50-54` to `65+`. That is four
#'   bands, decreasing with age.
#' * `region`: 1.3 for `east`, 0.75 for `central`, 1 for the other four.
#' * `vehicle_age`: `exp(-0.04 * vehicle_age)`.
#' * `bonus_malus`: `exp(0.01 * (bonus_malus - 100))`.
#'
#' It is built by the base-R script
#' `system.file("scripts", "policies.R", package = "zuactglm")`, whose
#' `make_policies()` gives this data set at its defaults (20 000 rows, seed
#' 2026).
#'
#' @format A data frame with 20 000 rows, one per policy-year, and 7 columns:
#' \describe{
#'   \item{policy_id}{integer policy key. Renewals of a policy share it, so
#'     cross-validation folds should be built on it.}
#'   \item{exposure}{years insured, from 0.1 to 1.}
#'   \item{driver_age}{ordered factor of 12 age bands, `18-20` to `65+`.}
#'   \item{region}{factor of 6 regions.}
#'   \item{vehicle_age}{integer vehicle age in years, 0 to 20.}
#'   \item{bonus_malus}{integer bonus-malus level, 50 to 150.}
#'   \item{claims}{integer claim count.}
#' }
#' @source Simulated by `inst/scripts/policies.R`.
"policies"
