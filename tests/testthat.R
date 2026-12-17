if (requireNamespace("testthat", quietly = TRUE)) {
  library(testthat)
  library(zuactglm)
  # CI sets ZUACTGLM_TEST_SHUFFLE=true to run each file's tests in random
  # order, printing the seed, which ZUACTGLM_TEST_SEED replays (#117), as
  # tools/ci-run-tests.R does. Unset, as on CRAN, the order is the files'.
  if (identical(Sys.getenv("ZUACTGLM_TEST_SHUFFLE"), "true")) {
    seed <- Sys.getenv("ZUACTGLM_TEST_SEED",
                       unset = as.character(as.integer(Sys.time())))
    cat("Test order seed (ZUACTGLM_TEST_SEED):", seed, "\n")
    set.seed(as.integer(seed))
    # Again on failure, where R CMD check shows the end of the output.
    withCallingHandlers(
      test_check("zuactglm", shuffle = TRUE),
      error = function(e) cat("Test order seed (ZUACTGLM_TEST_SEED):", seed, "\n")
    )
  } else {
    test_check("zuactglm")
  }
}
