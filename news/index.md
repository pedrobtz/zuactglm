# Changelog

## zuactglm 0.1.0

Initial release.

- [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  fits penalised generalised linear models for claim frequency, severity
  and pure premium: the `stats` families and `act_tweedie(power)`
  (`act_tweedie(NULL)` chooses the power by profile likelihood), with
  offsets and weights. Rows with zero exposure or weight are dropped and
  counted, a missing factor value becomes a `(missing)` level, and a
  model too large for `max_coef` is refused with `zuactglm_error_size`
  before any allocation. Unpenalised fits match
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html).
- Terms are built with
  [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md),
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
  [`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
  and
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md).
  A
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term merges adjacent levels of an ordered factor, optionally monotone;
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
  merges levels with the base;
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
  fits a cubic B-spline with a second-difference ridge, optionally
  monotone. Each term takes a lasso, ridge or no penalty, with weights
  and sign bounds, and all are solved by one bounded coordinate descent
  engine in C.
- `lambda` can be a single value, `"path"` (a warm-started path from the
  smallest λ that zeroes every penalised coefficient) or `"cv"` (grouped
  cross-validation with
  [`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
  by the minimum or one-standard-error rule).
  [`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md)
  returns the path and
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  refits without penalty on the selected structure, with Wald standard
  errors. A fit that does not converge is a `zuactglm_error_converge`
  error, never a warning.
- Factor levels with no rows stay in the fit and are priced as another
  level; `fit$empty_levels` lists them.
- `data` can be a function yielding batches (data frames, or `zuarrow`
  record batches when zuarrow is installed), fitted through the same
  engine as in-memory data. Accumulation runs in fixed row blocks on
  `threads` worker threads (OpenMP when available), and results are
  bit-identical across thread counts, batch sizes, and between streamed
  and in-memory data.
- Pricing outputs:
  [`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  (with refit Wald intervals),
  [`predict()`](https://rdrr.io/r/stats/predict.html) on the link,
  response or relativity scale,
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  and
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md).
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  exports one CSV table per factor term, `base_rate.csv` and a
  `tariff.json` with the package version, family, formula, λ, row count,
  exposure and a coefficient hash. Fits with a non-log link or a
  [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
  [`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
  or
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  term are refused by
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md),
  as the tables price as a base rate times a product of relativities.
- `policies`, a simulated motor portfolio with known bands, for the
  examples and the Get started vignette.
- [`zuactglm_info()`](https://pedrobtz.github.io/zuactglm/reference/zuactglm_info.md)
  reports the BLAS and LAPACK libraries used by R and the package’s
  build-time C flags. Data, size and convergence errors have the classes
  `zuactglm_error_data`, `zuactglm_error_size` and
  `zuactglm_error_converge`, all inheriting from `zuactglm_error`.
