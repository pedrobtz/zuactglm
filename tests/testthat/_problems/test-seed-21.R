# Extracted from test-seed.R:21

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "zuactglm", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
helper_fixture_names <- function() {
  files <- list.files(test_path(), pattern = "^helper-.*[.]R$", full.names = TRUE)
  out <- character(0)
  for (f in files) for (e in as.list(parse(f, keep.source = FALSE))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")) &&
        grepl("_fixture$", as.character(e[[2]])))
      out <- c(out, as.character(e[[2]]))
  }
  out
}

# test -------------------------------------------------------------------------
fixtures <- helper_fixture_names()
