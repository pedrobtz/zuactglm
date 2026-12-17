# The synthetic stand-in (design §9 Data, D24): the shipped data set is the
# script's output, and a fit recovers the structure the script put in.

test_that("the shipped policies data set is make_policies() at its defaults", {
  script <- system.file("scripts", "policies.R", package = "zuactglm")
  expect_true(nzchar(script))
  env <- new.env()
  sys.source(script, envir = env)
  withr::local_seed(1)
  before <- get(".Random.seed", envir = globalenv())
  expect_identical(env$make_policies(), zuactglm::policies)
  # Its seed is its own: the caller's stream is where it was (#63).
  expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("a cross-validated fit recovers the bands of the policies data", {
  d <- zuactglm::policies
  fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing") +
                   t_nominal(region, penalty = "lasso") + t_spline(vehicle_age) +
                   t_linear(bonus_malus),
                 family = poisson(), offset = log(exposure), data = d,
                 lambda = "cv", group = policy_id, k = 5L, nlambda = 10L)
  # Oracle: the relativities the script simulated from.
  true_age <- rep(c(2.0, 1.5, 1.0, 0.7), c(2L, 2L, 4L, 4L))
  true_band <- rep(1:4, c(2L, 2L, 4L, 4L))
  age <- act_relativities(fit, "driver_age")
  # Every true band boundary is a fitted one: no true step is merged away.
  for (j in which(diff(true_band) != 0))
    expect_true(age$group[j] != age$group[j + 1L],
                label = sprintf("boundary between %s and %s kept", age$level[j], age$level[j + 1L]))
  # Relativities within 25 % of the truth, against the fit's base level.
  expect_lt(max(abs(log(age$relativity) - log(true_age / true_age[age$base]))), log(1.25))
  # Region: the two true effects are kept, the four true ones stay near 1.
  reg <- act_relativities(fit, "region")
  true_reg <- c(north = 1, south = 1, east = 1.3, west = 1, central = 0.75, islands = 1)
  r <- setNames(reg$relativity, reg$level) / true_reg[reg$level[reg$base]]
  expect_gt(r[["east"]], 1.15)
  expect_lt(r[["central"]], 0.85)
  expect_lt(max(abs(log(r[c("north", "south", "west", "islands")]))), log(1.1))
  # Bonus-malus slope and the vehicle-age curve from the unpenalised refit.
  rf <- act_refit(fit)
  expect_equal(rf$coefficients[["bonus_malus"]], 0.01, tolerance = 0.2)
  grid <- d[rep(1L, 2L), ]
  grid$vehicle_age <- c(0L, 20L)
  eta <- predict(rf$fit, grid)
  expect_equal(eta[2] - eta[1], -0.04 * 20, tolerance = 0.2)
})
