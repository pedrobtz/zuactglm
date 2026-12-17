#' Numerical libraries and package build flags
#'
#' Inspect the libraries R uses for matrix operations and the package-specific
#' C compiler flags used when the loaded shared library was built.
#'
#' @return A named list:
#'   \describe{
#'     \item{`blas`}{the BLAS library R reports, from
#'       [base::extSoftVersion()], a character scalar;}
#'     \item{`lapack`}{the LAPACK library R reports, from
#'       [base::La_library()], a character scalar;}
#'     \item{`build_flags`}{the value of `PKG_CFLAGS` when the loaded shared
#'       library was compiled, a character scalar, possibly empty;}
#'     \item{`openmp`}{`TRUE` when the shared library was built with OpenMP,
#'       so the accumulation can run on several worker threads (D14);}
#'     \item{`omp_max_threads`}{the OpenMP runtime's maximum thread count, an
#'       integer, 1 without OpenMP;}
#'     \item{`threads`}{the worker threads the package's C code last ran
#'       with, an integer, as resolved from [act_fit()]'s `threads`; 1 before
#'       it first runs.}
#'   }
#'   The library values follow R's reporting on this platform.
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
