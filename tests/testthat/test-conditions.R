test_that("data errors preserve the condition hierarchy and diagnostic context", {
  call <- quote(act_fit(data = policies))
  err <- expect_error(
    abort_data("missing exposure", call = call, column = "exposure"),
    class = "zuactglm_error_data"
  )
  expect_s3_class(err, "zuactglm_error")
  expect_s3_class(err, "error")
  expect_identical(conditionMessage(err), "missing exposure")
  expect_identical(conditionCall(err), call)
  expect_identical(err$column, "exposure")
})

test_that("size errors can be caught by a handler for all package errors", {
  err <- tryCatch(abort_size("too large"), zuactglm_error = identity)
  expect_s3_class(err, "zuactglm_error_size")
  expect_s3_class(err, "error")
  expect_identical(conditionMessage(err), "too large")
  expect_null(conditionCall(err))
})

test_that("non-convergence signals a convergence error", {
  err <- expect_error(
    abort_converge("iteration limit"),
    class = "zuactglm_error_converge"
  )
  expect_s3_class(err, "zuactglm_error")
  expect_s3_class(err, "error")
  expect_identical(conditionMessage(err), "iteration limit")
})
