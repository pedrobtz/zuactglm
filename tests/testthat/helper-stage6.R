# Fixture for stage 6 (streaming, threads, invariance).
stream_fixture <- function(n = 300L, seed = 77L) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  exposure = runif(n, 0.5, 1),
                  g = factor(sample(paste0("grp", 1:12), n, replace = TRUE)))
  d$y <- rpois(n, 0.4 * d$exposure * exp(0.5 * d$x1 - 0.3 * d$x2))
  d
}

# Formulas for the stage-6 tests, created here so their environment is the
# helper's (objects defined inside a test file are not visible to the
# shuffled test runner).
thread_form <- y ~ t_linear(x1) + t_linear(x2) + t_nominal(g)
inv_form <- y ~ t_nominal(g) + t_linear(x1) + t_linear(x2) + t_linear(x3)

# R's own OpenMP compiler flags: SHLIB_OPENMP_CFLAGS in the Makeconf that
# builds packages, "" where R was built without OpenMP, NA without a
# Makeconf (#86). The package's Makevars builds with them, so a build under
# non-empty flags has OpenMP. They come from R's configuration, never from
# the package's build, so a failed build cannot make them empty.
r_openmp_flags <- function() {
  mk <- paste0(R.home("etc"), Sys.getenv("R_ARCH"), "/Makeconf")
  if (!file.exists(mk)) return(NA_character_)
  pat <- "^SHLIB_OPENMP_CFLAGS[[:space:]]*="
  line <- grep(pat, readLines(mk, warn = FALSE), value = TRUE)
  if (!length(line)) return("")
  trimws(sub(pat, "", line[length(line)]))
}

# Whether this build must have OpenMP: R's flags say so, or the environment
# does with ZUACTGLM_EXPECT_OPENMP=true (a macOS machine with libomp, where
# R's flags are empty and the configure probe supplies them).
openmp_expected <- function() {
  flags <- r_openmp_flags()
  (!is.na(flags) && nzchar(flags)) ||
    identical(tolower(Sys.getenv("ZUACTGLM_EXPECT_OPENMP")), "true")
}

# Skips, visibly, a test that needs worker threads, on a serial build or a
# single core; test-info.R asserts that the build is not serial where it
# must not be (#86).
skip_if_serial <- function() {
  info <- zuactglm_info()
  testthat::skip_if_not(isTRUE(info$openmp) && info$omp_max_threads > 1L,
                        "a serial build or a single core: no second thread can run")
}
