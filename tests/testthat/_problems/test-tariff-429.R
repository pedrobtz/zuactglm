# Extracted from test-tariff.R:429

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "zuactglm", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
dir_snapshot <- function(dir) {
  nm <- sort(list.files(dir, all.files = TRUE, no.. = TRUE))
  stats::setNames(lapply(file.path(dir, nm), function(f) readBin(f, "raw", file.size(f))), nm)
}

# test -------------------------------------------------------------------------
withr::local_seed(80)
n <- 3000L
d <- data.frame(zone = factor(sample(c("A", "B", "C"), n, TRUE)),
                  fuel = factor(sample(c("x", "y"), n, TRUE)))
d$y <- rpois(n, exp(-1 + 0.3 * (d$zone == "B") + 0.5 * (d$fuel == "y")))
fit1 <- act_fit(y ~ t_nominal(zone, penalty = "lasso") + t_nominal(fuel, penalty = "lasso"),
                  poisson(), data = d, lambda = 1e-3)
fit2 <- act_fit(y ~ t_nominal(zone, penalty = "lasso"), poisson(), data = d, lambda = 1e-3)
parent <- withr::local_tempdir()
out <- file.path(parent, "tariff")
act_tariff(fit1, out)
expect_setequal(list.files(out), c("tariff_1_zone.csv", "tariff_2_fuel.csv",
                                     "base_rate.csv", "tariff.json"))
act_tariff(fit2, out)
fresh <- file.path(parent, "fresh")
act_tariff(fit2, fresh)
expect_identical(dir_snapshot(out), dir_snapshot(fresh))
