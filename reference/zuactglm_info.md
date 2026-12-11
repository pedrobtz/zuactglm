# Numerical libraries and package build flags

Inspect the libraries R uses for matrix operations and the
package-specific C compiler flags used when the loaded shared library
was built.

## Usage

``` r
zuactglm_info()
```

## Value

A named list: `blas`, `lapack` and `build_flags` as character scalars,
plus `openmp`, `omp_max_threads` and `threads` for the worker threads
(D14).
[`base::extSoftVersion()`](https://rdrr.io/r/base/extSoftVersion.html),
and `lapack` is the library reported by
[`base::La_library()`](https://rdrr.io/r/base/La_library.html). The
values follow R's reporting on this platform. `build_flags` is the value
of `PKG_CFLAGS` at compilation, which may be empty.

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
#> [1] 1
#> 
```
