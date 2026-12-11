test_that("info reports the running R's numerical libraries and package build flags", {
  info <- zuactglm_info()
  expect_named(info, c("blas", "lapack", "build_flags"))
  for (field in info) {
    expect_type(field, "character")
    expect_length(field, 1L)
  }
  expect_identical(info$blas, unname(extSoftVersion()["BLAS"]))
  expect_identical(info$lapack, La_library())
  expect_false(is.na(info$build_flags))
})
