# The native entry points check their arguments before reading them. The R
# callers always pass well-formed ones, so these refusals are reached only
# here, each asserting its class (native coverage, Stage 9). Every call has
# a well-formed twin that succeeds, so a refusal is not the whole story.

test_that("zag_accumulate refuses malformed thread counts, budgets and layouts", {
  acc <- function(widths = 2L, strides = 0L, batches = list(), budget = Inf, threads = 1L)
    .Call(zuactglm:::C_zag_accumulate, widths, strides, batches, budget, threads)
  expect_identical(acc()$rhs, c(0, 0))
  for (threads in list(0L, c(1L, 2L), 1, NA_integer_))
    expect_error(acc(threads = threads), class = "zuactglm_error_data")
  # An integer budget is bytes as a double one is; 2 columns need 80.
  expect_identical(acc(budget = 80L), acc())
  expect_error(acc(budget = 79L), class = "zuactglm_error_size")
  # A budget of 2^64, (double)SIZE_MAX, or more is no limit, as Inf is: no
  # size_t holds it (#63).
  for (budget in list(2^64, 2^70, .Machine$double.xmax))
    expect_identical(acc(budget = budget), acc())
  for (budget in list(c(80, 80), "80", NA_integer_, NA_real_, NaN, -1))
    expect_error(acc(budget = budget), class = "zuactglm_error_data")
  layouts <- list(
    list(1, 0L), list(1L, 0), list(integer(0), integer(0)), list(c(1L, 1L), 0L),
    list(NA_integer_, 0L), list(1L, NA_integer_), list(0L, 0L), list(1L, -3L),
    list(2L, -1L), list(3L, 2L)
  )
  for (l in layouts)
    expect_error(acc(l[[1]], l[[2]]), class = "zuactglm_error_data")
  # The native column cap, 10^6, is checked before any workspace is sized:
  # at the cap the budget refuses the workspace, one above it the layout.
  expect_error(acc(1000000L, 0L, budget = 80), class = "zuactglm_error_size")
  expect_snapshot(acc(1000000L, 0L, budget = 80), error = TRUE)
  expect_error(acc(1000001L, 0L, budget = 80), class = "zuactglm_error_size")
  expect_snapshot(acc(1000001L, 0L, budget = 80), error = TRUE)
  expect_error(acc(999999L, 0L, budget = 80), class = "zuactglm_error_size")
  expect_snapshot(acc(999999L, 0L, budget = 80), error = TRUE)
  expect_error(acc(batches = 1), class = "zuactglm_error_data")
})

test_that("zag_accumulate refuses malformed batches", {
  acc <- function(batch)
    .Call(zuactglm:::C_zag_accumulate, c(1L, 2L), c(-1L, 0L), list(batch), Inf, 1L)
  good <- list(list(c(1, 2), c(0L, 2L)), c(1, 1), c(0.5, 1))
  expect_identical(acc(good)$rhs, c(2.5, 0, 1))
  bad <- list(
    good[1:2],
    list(1, c(1, 1), c(0.5, 1)),
    list(good[[1]][1], c(1, 1), c(0.5, 1)),
    list(good[[1]], c(1L, 1L), c(0.5, 1)),
    list(good[[1]], c(1, 1), c(0.5, 1, 2)),
    list(list(c(1L, 2L), c(0L, 2L)), c(1, 1), c(0.5, 1)),
    list(list(c(1, 2, 3), c(0L, 2L)), c(1, 1), c(0.5, 1)),
    list(list(c(1, 2), c(0, 2)), c(1, 1), c(0.5, 1)),
    list(list(c(1, 2), c(3L, 0L)), c(1, 1), c(0.5, 1)),
    list(list(c(1, NA), c(0L, 2L)), c(1, 1), c(0.5, 1))
  )
  for (b in bad) expect_error(acc(b), class = "zuactglm_error_data")
})

test_that("zag_accumulate_rows refuses malformed block and interaction columns", {
  rows <- function(widths, strides, cols, w = c(1, 1), size = 2L)
    .Call(zuactglm:::C_zag_accumulate_rows, widths, strides, cols, w, w, size, Inf, 1L)
  B <- matrix(c(1, 0, 0.5, 2), 2L)
  expect_identical(rows(2L, -2L, list(B))$rhs, colSums(B))
  expect_identical(rows(2L, 2L, list(list(c(1L, 0L), c(2L, 1L))))$rhs, c(0, 1))
  bad <- list(
    list(2L, -2L, list(c(B))), list(2L, -2L, list(B[, 1, drop = FALSE])),
    list(2L, -2L, list(B[1, , drop = FALSE])), list(2L, -2L, list(B > 0)),
    list(2L, 2L, list(c(1L, 0L))), list(2L, 2L, list(list(c(1L, 0L)))),
    list(2L, 2L, list(list(c(1, 0), c(2L, 1L)))), list(2L, 2L, list(list(c(1L, 0L), 2L))),
    list(2L, 2L, list(list(c(1L, 0L), c(3L, 1L)))), list(2L, -2L, list(B, B)),
    list(2L, -2L, B)
  )
  for (b in bad) expect_error(rows(b[[1]], b[[2]], b[[3]]), class = "zuactglm_error_data")
  expect_error(rows(2L, -2L, list(B), w = 1:2), class = "zuactglm_error_data")
  expect_error(rows(2L, -2L, list(B), size = 0L), class = "zuactglm_error_data")
})

test_that("the memory budget caps the threads, never the result (D13)", {
  acc <- function(budget, threads) {
    out <- .Call(zuactglm:::C_zag_accumulate, 2L, 0L,
                 list(list(list(c(1L, 2L, 0L)), c(1, 2, 3), c(1, 1, 1))), budget, threads)
    list(out = out, threads = .Call(zuactglm:::C_zag_thread_info)$threads)
  }
  # In doubles: (threads + 2) block buffers of k (k + 1) / 2 + k cells and a
  # row scratch of 4 * 2048 + k + 16 cells per thread (design §4.5).
  need <- function(t) 8 * ((t + 2) * 5 + t * (4 * 2048 + 2 + 16))
  ref <- acc(Inf, 1L)
  expect_identical(ref$threads, 1L)
  for (t in 2:4) {
    expect_identical(acc(need(t), t)$threads, t)
    expect_identical(acc(need(t) - 1, t)$threads, t - 1L)
    expect_identical(acc(need(t) - 1, t)$out, ref$out)
  }
  # One thread runs whenever the dense Hessian fits.
  expect_identical(acc(80, 4L)$threads, 1L)
})

test_that("zag_solve and zag_inner refuse malformed systems and controls", {
  H <- diag(2); g <- c(1, 2)
  expect_identical(.Call(zuactglm:::C_zag_solve, H, g), g)
  for (a in list(list(c(H), g), list(H, 1:2), list(H, 1), list(diag(3), g)))
    expect_error(.Call(zuactglm:::C_zag_solve, a[[1]], a[[2]]), class = "zuactglm_error_data")
  inner <- function(H = diag(2), g = c(1, 2), quad = NULL, la = c(0, 0), ri = c(0, 0),
                    lo = c(-Inf, -Inf), hi = c(Inf, Inf), maxit = 10L, tol = 1e-12)
    .Call(zuactglm:::C_zag_inner, H, g, quad, la, ri, lo, hi, maxit, tol, NULL)
  expect_identical(inner()$beta, c(1, 2))
  bad <- list(
    list(H = c(1, 0, 0, 1)), list(g = 1:2), list(H = diag(3)), list(quad = 1),
    list(quad = diag(3)), list(maxit = 0L), list(maxit = 1), list(maxit = c(1L, 1L)),
    list(tol = 0), list(tol = Inf), list(tol = 1L), list(la = c(-1, 0)),
    list(ri = c(0, Inf)), list(lo = c(1, NA)), list(lo = c(2, 0), hi = c(1, 0)),
    list(la = 0),
    # A NaN bound, which orders against nothing, is refused as NA is (#63).
    list(lo = c(NaN, 0)), list(hi = c(0, NaN))
  )
  for (b in bad) expect_error(do.call(inner, b), class = "zuactglm_error_data")
})

test_that("the family and product entry points refuse malformed vectors", {
  expect_identical(.Call(zuactglm:::C_zag_family_mu, 1L, 0, 1L), 1)
  for (code in list(3L, 1, c(1L, 2L)))
    expect_error(.Call(zuactglm:::C_zag_family_mu, code, 0, 1L), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_mu, 1L, 0L, 1L), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_wz, 1L, 1, 1, 0, 0L, 1, 1L),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_family_dev, 2L, 1, 1L, 1, 1L),
               class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_matvec, diag(2), 1:2), class = "zuactglm_error_data")
  expect_error(.Call(zuactglm:::C_zag_map_quadratic, diag(2), diag(2), 1:2),
               class = "zuactglm_error_data")
})
