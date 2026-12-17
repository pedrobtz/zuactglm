# Run from the checkout against the installed package (including gcov builds).
seed <- Sys.getenv(
  "ZUACTGLM_TEST_SEED",
  unset = as.character(as.integer(Sys.time()))
)
cat("Test order seed (ZUACTGLM_TEST_SEED):", seed, "\n")
# The build under test: its flags, OpenMP and thread counts (#86).
str(zuactglm::zuactglm_info())
set.seed(as.integer(seed))
testthat::test_dir(
  "tests/testthat",
  package = "zuactglm",
  load_package = "installed",
  reporter = "summary",
  stop_on_failure = TRUE,
  shuffle = TRUE
)
