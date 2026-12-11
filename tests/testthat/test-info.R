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
