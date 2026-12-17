# The synthetic stand-in for freMTPL2 (design §9 Data, D17, D24): a motor
# portfolio with known bands, used by the vignette and the examples, and by
# tests/testthat/test-policies.R, which checks that a fit recovers its
# structure. Base R only, with a fixed seed. freMTPL2 itself is never
# shipped.
#
# The shipped data set is make_policies() at its defaults. To rebuild
# data/policies.rda, run from the package root:
#   Rscript -e 'source("inst/scripts/policies.R"); policies <- make_policies();
#     save(policies, file = "data/policies.rda", compress = "xz", version = 2)'
#
# The true model has a log link and Poisson claim counts, with exposure as
# the offset. The base frequency is 0.3 claims per policy-year. It is
# multiplied by these relativities:
#   driver_age  2.0 for 18-20 and 21-23; 1.5 for 24-26 and 27-29;
#               1.0 from 30-34 to 45-49; 0.7 from 50-54 to 65+. That is four
#               bands, decreasing with age.
#   region      1.3 for east, 0.75 for central, 1 for north, south, west and
#               islands.
#   vehicle_age exp(-0.04 * vehicle_age), a smooth decline.
#   bonus_malus exp(0.01 * (bonus_malus - 100)).

make_policies <- function(n = 20000L, seed = 2026L) {
  # The seed is the function's own: the caller's random stream is put back
  # on exit, or removed if there was none (#63).
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had_seed) {
    assign(".Random.seed", old_seed, envir = globalenv())
  } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(seed)
  bands <- c("18-20", "21-23", "24-26", "27-29", "30-34", "35-39", "40-44",
             "45-49", "50-54", "55-59", "60-64", "65+")
  band_rel <- rep(c(2.0, 1.5, 1.0, 0.7), c(2L, 2L, 4L, 4L))
  regions <- c("north", "south", "east", "west", "central", "islands")
  region_rel <- c(north = 1, south = 1, east = 1.3, west = 1, central = 0.75,
                  islands = 1)
  age <- sample(seq_along(bands), n, TRUE,
                prob = c(2, 3, 4, 5, 8, 9, 9, 9, 8, 7, 6, 8))
  region <- sample(regions, n, TRUE, prob = c(30, 20, 15, 15, 12, 8))
  d <- data.frame(
    policy_id = sample.int(as.integer(n * 0.6), n, TRUE),
    exposure = round(runif(n, 0.1, 1), 2),
    driver_age = factor(bands[age], levels = bands, ordered = TRUE),
    region = factor(region, levels = regions),
    vehicle_age = sample(0:20, n, TRUE),
    bonus_malus = pmin(150L, 50L + rpois(n, 8) * sample(c(0L, 5L), n, TRUE,
                                                        prob = c(0.6, 0.4)))
  )
  rate <- 0.3 * band_rel[age] * region_rel[region] *
    exp(-0.04 * d$vehicle_age) * exp(0.01 * (d$bonus_malus - 100))
  d$claims <- rpois(n, d$exposure * unname(rate))
  d <- d[order(d$policy_id), ]
  rownames(d) <- NULL
  d
}
