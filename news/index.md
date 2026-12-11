# Changelog

## zuactglm 0.0.0.9000

- The C accumulation core (`src/core/zag_*.c`) computes X’WX and X’Wz in
  fixed row blocks added in block order, with factor columns kept as
  level indices, and builds and runs without R through `ctest/`.
- [`zuactglm_info()`](https://pedrobtz.github.io/zuactglm/reference/zuactglm_info.md)
  reports the BLAS and LAPACK libraries used by R and the package’s
  build-time C flags.
- Data, size and convergence errors can be caught individually or
  through the shared `zuactglm_error` class.
