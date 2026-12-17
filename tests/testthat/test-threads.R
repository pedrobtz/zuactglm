# Stage 6: thread resolution (D14) — argument, option, and the environment
# caps; forked children fall back to one thread.

test_that("the threads argument is validated and capped by the OpenMP maximum", {
  d <- stream_fixture(150L)
  info <- zuactglm_info()
  fit <- act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                 lambda = 0.01, threads = 1000L)
  expect_gte(fit$threads, 1L)
  expect_lte(fit$threads, info$omp_max_threads)
  expect_error(act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                       lambda = 0.01, threads = 0),
               class = "zuactglm_error_data")
  expect_error(act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                       lambda = 0.01, threads = 1.5),
               class = "zuactglm_error_data")
  expect_error(act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                       lambda = 0.01, threads = "2"),
               class = "zuactglm_error_data")
  expect_error(act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                       lambda = 0.01, threads = c(1L, 2L)),
               class = "zuactglm_error_data")
  expect_error(act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                       lambda = 0.01, threads = Inf),
               class = "zuactglm_error_data")
  expect_error(act_fit(thread_form, poisson(), offset = log(exposure), data = d,
                       lambda = 0.01, threads = .Machine$integer.max + 1),
               class = "zuactglm_error_data")
})

test_that("the C thread limit straddles ZAG_MAX_THREADS = 64 and zero is refused", {
  fx <- accumulation_fixture(64L)
  ref <- act_accumulate_blocks(fx$widths, fx$strides, list(fx$batch(seq_len(64L))),
                          threads = 1L)
  for (th in c(63L, 64L, 65L, 1000L)) {
    acc <- act_accumulate_blocks(fx$widths, fx$strides, list(fx$batch(seq_len(64L))),
                             threads = th)
    expect_identical(acc, ref) # capped at 64, never an error above it
  }
  expect_error(act_accumulate_blocks(fx$widths, fx$strides, list(fx$batch(seq_len(64L))),
                                 threads = 0L),
               class = "zuactglm_error_data")
})

test_that("the zuactglm.threads option sets the default thread count", {
  d <- stream_fixture(150L)
  fit <- withr::with_options(list(zuactglm.threads = 1L),
                             act_fit(thread_form, poisson(), offset = log(exposure),
                                     data = d, lambda = 0.01))
  expect_equal(fit$threads, 1L)
})

test_that("OMP_THREAD_LIMIT and _R_CHECK_LIMIT_CORES_ cap the resolved threads", {
  # On a serial build every count is 1 and no cap could be seen (#86).
  skip_if_serial()
  d <- stream_fixture(150L)
  run <- function(env) withr::with_envvar(env, act_fit(
    thread_form, poisson(), offset = log(exposure), data = d, lambda = 0.01, threads = 8L))
  free <- run(c(OMP_THREAD_LIMIT = NA, `_R_CHECK_LIMIT_CORES_` = NA))
  expect_identical(free$threads, min(8L, zuactglm_info()$omp_max_threads))
  expect_gt(free$threads, 1L)
  expect_identical(run(c(OMP_THREAD_LIMIT = "1", `_R_CHECK_LIMIT_CORES_` = NA))$threads, 1L)
  expect_identical(run(c(OMP_THREAD_LIMIT = "2", `_R_CHECK_LIMIT_CORES_` = NA))$threads, 2L)
  expect_identical(run(c(OMP_THREAD_LIMIT = NA, `_R_CHECK_LIMIT_CORES_` = "TRUE"))$threads, 2L)
})

test_that("a forked child resolves to one thread", {
  skip_if(.Platform$OS.type == "windows", "mcparallel needs fork")
  skip_on_cran()
  # On a serial build the parent resolves to one thread too (#86).
  skip_if_serial()
  d <- stream_fixture(150L)
  parent <- act_fit(thread_form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  expect_gt(parent$threads, 1L)
  p <- parallel::mcparallel(
    act_fit(thread_form, poisson(), offset = log(exposure), data = d,
            lambda = 0.01),
    silent = TRUE)
  fit <- parallel::mccollect(p)[[1]]
  expect_s3_class(fit, "act_fit")
  expect_equal(fit$threads, 1L)
})

test_that("a fork is detected by its process id, not by parallel's internals (#108)", {
  skip_if(.Platform$OS.type == "windows", "mcparallel needs fork")
  skip_on_cran()
  expect_false(zuactglm:::act_forked())
  # Oracle: the child's process id differs from the parent's.
  p <- parallel::mcparallel(list(forked = zuactglm:::act_forked(), pid = Sys.getpid()),
                            silent = TRUE)
  child <- parallel::mccollect(p)[[1]]
  expect_true(child$forked)
  expect_false(child$pid == Sys.getpid())
  # The thread resolution no longer reaches parallel's unexported isChild();
  # covr adds its own ::: calls to the body, so only that name is looked for.
  expect_false(any(grepl("isChild", deparse(body(zuactglm:::act_resolve_threads)),
                         fixed = TRUE)))
})

test_that("zuactglm_info reports the threading build facts", {
  info <- zuactglm_info()
  expect_true(is.logical(info$openmp))
  expect_type(info$omp_max_threads, "integer")
  expect_gte(info$omp_max_threads, 1L)
  expect_type(info$threads, "integer")
  # A serial build has one thread to offer (#64).
  if (!info$openmp) expect_identical(info$omp_max_threads, 1L)
  # threads is what the last fit ran with: one when asked for one, and the
  # fit's own resolved count when left to the default.
  d <- stream_fixture(150L)
  one <- act_fit(thread_form, poisson(), offset = log(exposure), data = d, lambda = 0.01,
                 threads = 1L)
  expect_identical(one$threads, 1L)
  expect_identical(zuactglm_info()$threads, 1L)
  free <- act_fit(thread_form, poisson(), offset = log(exposure), data = d, lambda = 0.01)
  expect_identical(zuactglm_info()$threads, free$threads)
  expect_lte(free$threads, info$omp_max_threads)
})
