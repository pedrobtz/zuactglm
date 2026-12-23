# Changelog

## zuactglm 0.1.0

Initial release.

- [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  fits penalised generalised linear models for claim frequency, severity
  and pure premium: the `stats` families and `act_tweedie(power)`
  (`act_tweedie(NULL)` chooses the power by profile likelihood), with
  offsets and weights. Rows with zero exposure or weight are dropped and
  counted (a negative or non-finite weight is refused, as
  [`glm()`](https://rdrr.io/r/stats/glm.html) refuses it), a missing
  factor value becomes a `(missing)` level, a missing numeric value gets
  an indicator with `na = "level"`, and a model too large for `max_coef`
  is refused with `zuactglm_error_size`, naming its largest terms,
  before its spline bases or its Hessian are allocated. Unpenalised fits
  match [`stats::glm()`](https://rdrr.io/r/stats/glm.html) run to
  convergence, to 1e-8 relative in every coefficient, halving as it does
  a step that leaves the family’s domain: under a non-canonical link
  (Gamma, inverse Gaussian or Tweedie with the log link), where IRLS
  converges linearly, it stops only once the step in the coefficients is
  small as well as the deviance change, and `maxit` defaults to 100; a
  term column that is zero on every kept row is refused with
  `zuactglm_error_data`, as is any control or term argument of the wrong
  type or outside its range.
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
  term merges adjacent levels of an ordered factor, optionally monotone
  (a character vector, which declares no order, is refused);
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
  merges levels with the base;
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
  fits a cubic B-spline with a second-difference ridge, optionally
  monotone, held constant beyond its boundary knots (default quantile
  knots that repeat, on tied values, are refused). Each term takes a
  lasso, ridge or no penalty, with weights and sign bounds, and all are
  solved by one bounded coordinate descent engine in C, whose stop test
  is relative to each coefficient, so a covariate’s units change neither
  whether nor how closely a fit converges. The lasso and the ridge both
  act on standardised coefficients, as `glmnet`’s `standardize = TRUE`
  does, so rescaling a variable changes nothing and a thin level is not
  shrunk harder for being thin; `act_fit(scale = FALSE)` penalises the
  coefficients as they are, as `standardize = FALSE` does.
- `lambda` can be a single value, `"path"` (a warm-started path from the
  smallest λ that zeroes every lasso coefficient, with the unpenalised
  terms fitted, as `glmnet` fits its unpenalised columns, and the ridge
  terms under their ridge at that λ; a model with ridge terms only has
  no such λ and is fitted at a numeric one) or `"cv"` (grouped
  cross-validation with
  [`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
  whose fold is a hash of the key’s canonical text, so an integer and a
  double key of one value, or one text in two encodings, share a fold,
  by the minimum or one-standard-error rule; a group key that leaves a
  fold empty is refused). A fit’s `deviance` is the model’s deviance and
  its `objective` the penalised objective it minimises;
  [`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md)
  returns both along the path, with the coefficients.
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  refits without penalty on the selected structure, with Wald standard
  errors, after checking that the training data it re-reads is the data
  of the fit. A fit that does not converge is a
  `zuactglm_error_converge` error, never a warning.
- Factor levels with no rows stay in the fit and are priced as another
  level, as is a numeric term’s missing value when no kept row has one;
  `fit$empty_levels` lists them.
- `data` can be a function returning a data frame or a list of batches
  (data frames, or `zuarrow` record batches when zuarrow is installed),
  called once per read, and fitted through the same engine as in-memory
  data; a function that returns a bare data frame is called twice and
  refused with `zuactglm_error_data` unless both calls return identical
  data, so a generator yielding one chunk per call is refused rather
  than fitted on its first chunk; a factor keeps one level order across
  batches that carry only their own levels. Accumulation runs in fixed
  row blocks on `threads` worker threads, and results are bit-identical
  across thread counts, batch sizes, and between streamed and in-memory
  data. The threads are OpenMP, built with R’s own OpenMP flags on every
  platform, Windows included; on macOS, whose R has none, `configure`
  looks for a libomp, and without one the package builds serial.
  `zuactglm_info()$openmp` says which.
- Pricing outputs:
  [`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md)
  (one table per fused or monotone-spline term, in formula order, named
  by the term’s label),
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  (with refit Wald intervals),
  [`predict()`](https://rdrr.io/r/stats/predict.html) on the link,
  response or relativity scale,
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md)
  (rows tied on the predicted rate stay in one group, as they form one
  block in
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md),
  so neither depends on the row order, and its double lift takes one
  pass over the rows, whatever the groups),
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  and
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md)
  (the new fit’s refit relativities on the old fit’s base, both Ginis at
  one exposure), which evaluate the fit’s offset on the data they score
  and refuse one of the wrong length, as `act_refit(data =)` refuses an
  offset or weights of the wrong length.
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  exports one CSV table per factor term, `tariff_<k>_<label>.csv` from
  the term’s position and its expression reduced to portable characters,
  so the names differ on a case-insensitive filesystem and are valid on
  Windows, `base_rate.csv` and a `tariff.json` with each term’s file,
  the package version, family, link, Tweedie power (with the profile
  that chose it), formula, λ, whether the penalty was scaled, row count,
  exposure and a coefficient hash; its `tables` and `empty_levels` are
  objects keyed by variable, [`{}`](https://rdrr.io/r/base/Paren.html)
  when no factor term is left. Fits with a non-log link or a
  [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
  [`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
  or
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  term are refused by
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md),
  as the tables price as a base rate times a product of relativities.
  The export is written beside its directory and renamed into place, so
  a failed write leaves the directory as it was; it replaces a previous
  tariff whole and refuses a directory holding anything else.
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  and
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md)
  refit each fit once, whatever the number of its terms, so a streamed
  fit’s source is read once more per fit. Relativities need a log link:
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md),
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md)
  and `predict(type = "relativity")` refuse a fit with any other link
  with `zuactglm_error_data`, as
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  does, since the ratio of means is then no relativity and its interval
  can be reversed;
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  gives such a fit’s link-scale Wald coefficients, standard errors and
  covariance.
- [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)‘s
  CSV tables and `tariff.json`, and
  [`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md)’s
  keys, write each double as the C library’s `"%.17g"` text, so it reads
  back bit for bit on every platform. R’s
  [`sprintf()`](https://rdrr.io/r/base/sprintf.html) gets the last
  digits wrong on Windows arm64, where the export did not read back and
  the folds differed from other platforms’
  ([\#141](https://github.com/pedrobtz/zuactglm/issues/141)).
- `policies`, a simulated motor portfolio with known bands, for the
  examples and the Get started vignette.
- [`zuactglm_info()`](https://pedrobtz.github.io/zuactglm/reference/zuactglm_info.md)
  reports the BLAS and LAPACK libraries used by R, the package’s
  build-time C flags, whether it was built with OpenMP (`openmp`), the
  OpenMP runtime’s maximum thread count (`omp_max_threads`) and the
  worker threads its C code last ran with (`threads`). Data, size and
  convergence errors have the classes `zuactglm_error_data`,
  `zuactglm_error_size` and `zuactglm_error_converge`, all inheriting
  from `zuactglm_error`.
