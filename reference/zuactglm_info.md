# Numerical libraries and package build flags

Inspect the libraries R uses for matrix operations and the
package-specific C compiler flags used when the loaded shared library
was built.

## Usage

``` r
zuactglm_info()
```

## Value

A named list:

- `blas`:

  the BLAS library R reports, from
  [`base::extSoftVersion()`](https://rdrr.io/r/base/extSoftVersion.html),
  a character scalar;

- `lapack`:

  the LAPACK library R reports, from
  [`base::La_library()`](https://rdrr.io/r/base/La_library.html), a
  character scalar;

- `build_flags`:

  the value of `PKG_CFLAGS` when the loaded shared library was compiled,
  a character scalar, possibly empty;

- `openmp`:

  `TRUE` when the shared library was built with OpenMP, so the
  accumulation can run on several worker threads (D14);

- `omp_max_threads`:

  the OpenMP runtime's maximum thread count, an integer, 1 without
  OpenMP;

- `threads`:

  the worker threads the package's C code last ran with, an integer, as
  resolved from
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)'s
  `threads`; 1 before it first runs.

The library values follow R's reporting on this platform.

## Examples

``` r
zuactglm_info()
#> $blas
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
#> 
#> $lapack
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so"
#> 
#> $build_flags
#> [1] "-fvisibility=hidden -fopenmp"
#> 
#> $openmp
#> [1] TRUE
#> 
#> $omp_max_threads
#> [1] 4
#> 
#> $threads
#> [1] 4
#> 
```
