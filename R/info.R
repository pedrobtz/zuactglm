#' Numerical libraries and package build flags
#'
#' Inspect the libraries R uses for matrix operations and the package-specific
#' C compiler flags used when the loaded shared library was built.
#'
#' @return A named list: `blas`, `lapack` and `build_flags` as character
#'   scalars, plus `openmp`, `omp_max_threads` and `threads` for the worker
#'   threads (D14).
#'   [base::extSoftVersion()], and `lapack` is the library reported by
#'   [base::La_library()]. The values follow R's reporting on this platform.
#'   `build_flags` is the value of `PKG_CFLAGS` at compilation, which may be
#'   empty.
#' @examples
#' zuactglm_info()
#' @export
zuactglm_info <- function() {
  ti <- .Call(C_zag_thread_info)
  list(
    blas = unname(extSoftVersion()["BLAS"]),
    lapack = La_library(),
    build_flags = .Call(C_zag_build_flags),
    openmp = ti$openmp,
    omp_max_threads = ti$omp_max_threads,
    threads = ti$threads
  )
}
