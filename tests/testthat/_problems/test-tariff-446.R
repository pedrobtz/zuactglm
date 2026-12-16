# Extracted from test-tariff.R:446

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
f <- tariff_fixture_fit()
parent <- withr::local_tempdir()
other <- file.path(parent, "other")
dir.create(other)
writeLines("keep me", file.path(other, "notes.txt"))
before <- dir_snapshot(other)
