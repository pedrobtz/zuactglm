# Changelog

## zuactglm 0.0.0.9000

- Pricing outputs and tariff export:
  `act_relativities(fit, term, interval = "refit")` gives per-level
  relativities, merged groups, standard errors and refit Wald intervals
  (levels merged with the base are flagged, not given zero-width
  intervals; D15), `predict(fit, newdata, type = "relativity")` predicts
  on the relativity scale, and
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  and
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md)
  score a fit on data. `act_tariff(fit, path)` exports one CSV table per
  factor term plus `base_rate.csv`, and one `tariff.json` document with
  the package version, family, formula, λ, row count, exposure and a
  hash of the coefficient vector; `zujson` (Suggests) reads it back in
  the tests.
- [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  fits unpenalised GLMs from
  [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
  [`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
  and
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  terms on a data frame, for the `stats` families and
  `act_tweedie(power)`, matching
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html). IRLS runs over the
  C accumulation core with a line search on the deviance;
  `predict(fit, newdata, type = "link" | "response")` predicts without
  the offset. Zero-exposure and zero-weight rows are dropped and
  counted, a missing factor value is a `(missing)` level, a numeric
  missing value is an error unless the term says `na = "level"`, and
  `max_coef` is refused with `zuactglm_error_size` before any
  allocation.
- [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  takes `lambda =` and per-term `penalty = "lasso" | "ridge" | "none"`,
  `weight =` and sign `bound =` on
  [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md):
  the inner step is bounded coordinate descent in C on the K x K system,
  and every fit stores its KKT residual (`fit$kkt`), checked in the
  tests against a brute-force oracle. `lambda = 0` reproduces
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html).
- The C accumulation core (`src/core/zag_*.c`) computes X’WX and X’Wz in
  fixed row blocks added in block order, with factor columns kept as
  level indices, and builds and runs without R through `ctest/`.
- [`zuactglm_info()`](https://pedrobtz.github.io/zuactglm/reference/zuactglm_info.md)
  reports the BLAS and LAPACK libraries used by R and the package’s
  build-time C flags.
- Data, size and convergence errors can be caught individually or
  through the shared `zuactglm_error` class.
- [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  takes `lambda = "path"` or `"cv"`: a λ path from λ_max down a log grid
  with warm starts, and grouped cross-validation with
  [`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md)
  (a pure hash of the group key) selecting λ by `rule = "min"` or
  `"1se"`. `act_path(fit)` returns the path; `act_refit(fit)` refits
  without penalty on the selected structure (merged levels collapsed,
  zero terms dropped) with Wald standard errors. `act_tweedie(NULL)`
  chooses the power by profile likelihood over a grid on (1, 2).
- [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  accepts `data` as a function called once to yield a list of batches
  (data frames, or zuarrow stream handles when zuarrow is installed);
  batches are assembled and fitted through the same engine,
  bit-identically to in-memory data. Accumulation runs in row blocks on
  `threads` worker threads (OpenMP when available, serial otherwise)
  with results bit-identical across thread counts and
  `options(zuactglm.batch_size =)`; the resolved thread count respects
  `OMP_THREAD_LIMIT`, `_R_CHECK_LIMIT_CORES_` and forked children, and
  is stored in `fit$threads` and reported by
  [`zuactglm_info()`](https://pedrobtz.github.io/zuactglm/reference/zuactglm_info.md).
- `t_fused(f, monotone =)` fuses adjacent levels of an ordered factor by
  split coding onto the inner solver; `t_spline(x, df =, monotone =)`
  fits a cubic B-spline (quantile knots) with a second-difference ridge.
  Penalty weights follow §6.4: √(π(1−π)) per nominal level,
  √(π\_{j−1}+π_j) per fused step, weighted sd for linear and spline
  columns, computed once from the null fit. `act_groups(fit)` reports
  level merges, with lasso merges shown apart from constraint ties. The
  C core accumulates dense block terms (spline bases) alongside the
  sparse factor and linear encodings.
