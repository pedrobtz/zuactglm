test_that("info reports the running R's numerical libraries, build flags and threads", {
  info <- zuactglm_info()
  expect_named(info, c("blas", "lapack", "build_flags", "openmp",
                        "omp_max_threads", "threads"))
  for (field in c("blas", "lapack", "build_flags")) {
    expect_type(info[[field]], "character")
    expect_length(info[[field]], 1L)
  }
  expect_identical(info$blas, unname(extSoftVersion()["BLAS"]))
  expect_identical(info$lapack, La_library())
  expect_false(is.na(info$build_flags))
  expect_type(info$openmp, "logical")
  expect_gte(info$omp_max_threads, 1L)
  expect_gte(info$threads, 1L)
})

test_that("r_openmp_flags() reads what make reads from R's Makeconf (#86)", {
  make <- Sys.which(strsplit(Sys.getenv("MAKE", "make"), " ", fixed = TRUE)[[1L]][1L])
  skip_if(!nzchar(make), "no make on the PATH")
  mk <- paste0(R.home("etc"), Sys.getenv("R_ARCH"), "/Makeconf")
  cfg <- file.path(R.home("share"), "make", "config.mk")
  skip_if_not(file.exists(mk) && file.exists(cfg), "no Makeconf or config.mk")
  # R CMD config's own route, which refuses this variable by name: make
  # evaluates the Makeconf and prints it.
  out <- system2(make, c("-s", "--no-print-directory", "-f", shQuote(mk), "-f", shQuote(cfg),
                         "print", paste0("R_HOME=", shQuote(R.home())),
                         "VAR=SHLIB_OPENMP_CFLAGS"), stdout = TRUE)
  expect_identical(r_openmp_flags(), trimws(paste(out, collapse = " ")))
})

test_that("the build has OpenMP wherever R's flags or the environment say it must (#86)", {
  info <- zuactglm_info()
  # The binary has OpenMP exactly when its build flags carry an OpenMP flag,
  # and they carry R's own whenever R has them.
  expect_identical(info$openmp, grepl("openmp", info$build_flags, fixed = TRUE))
  flags <- r_openmp_flags()
  if (!is.na(flags) && nzchar(flags))
    expect_true(grepl(flags, info$build_flags, fixed = TRUE), label = info$build_flags)
  skip_if_not(openmp_expected(), paste(
    "R's Makeconf has no SHLIB_OPENMP_CFLAGS and ZUACTGLM_EXPECT_OPENMP is not",
    "\"true\": a serial build is legitimate here"))
  expect_true(info$openmp, label = sprintf("OpenMP in a build with flags \"%s\"", info$build_flags))
})
