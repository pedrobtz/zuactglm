# zuactglm 0.0.0.9000

* `act_fit()` fits unpenalised GLMs from `t_linear()`, `t_nominal()`,
  `t_inter()` and `t_fixed()` terms on a data frame, for the `stats`
  families and `act_tweedie(power)`, matching `stats::glm()`. IRLS runs
  over the C accumulation core with a line search on the deviance;
  `predict(fit, newdata, type = "link" | "response")` predicts without
  the offset. Zero-exposure and zero-weight rows are dropped and counted,
  a missing factor value is a `(missing)` level, a numeric missing value
  is an error unless the term says `na = "level"`, and `max_coef` is
  refused with `zuactglm_error_size` before any allocation.
* The C accumulation core (`src/core/zag_*.c`) computes X'WX and X'Wz in fixed
  row blocks added in block order, with factor columns kept as level indices,
  and builds and runs without R through `ctest/`.
* `zuactglm_info()` reports the BLAS and LAPACK libraries used by R and the
  package's build-time C flags.
* Data, size and convergence errors can be caught individually or through
  the shared `zuactglm_error` class.
