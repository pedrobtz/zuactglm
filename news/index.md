# Changelog

## zuactglm 0.0.0.9000

- The Tweedie profile-likelihood fits over the power grid now use the
  call’s `threads` and `batch_size`, as the final fit does; they ran on
  one thread with the default batch size. Results do not change
  ([\#51](https://github.com/pedrobtz/zuactglm/issues/51)).
- The design no longer promises that a large number of coefficients runs
  on fewer threads before it is refused: `max_coef` alone refuses a
  model, and section 4.5 gives the measured memory instead of a byte
  formula (D13, [\#49](https://github.com/pedrobtz/zuactglm/issues/49)).
- A missing factor value no longer reorders the factor’s levels or drops
  its unused ones: the declared levels keep their order and the
  `ordered` class, and `(missing)` is added last, so a
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term fuses the bands in their declared order and an unused band is
  priced as an empty level. In a
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term `(missing)` is kept off the chain of adjacent levels (D28): its
  own step from the base is lassoed with weight √(π(missing) + π(base))
  and has no monotone bound, so it merges with the base or with nothing.
  It is in the base’s group when that step is zero, when it has no rows,
  and in a cross-validation fold with no missing value in its training
  rows;
  [`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  and
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  show it there, so a group is no longer always a run of adjacent
  levels. `(missing)` is never the default base of a
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  or
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
  term, and `base = "(missing)"` on a
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term is `zuactglm_error_data`. A fit whose data has no missing value
  refuses one in [`predict()`](https://rdrr.io/r/stats/predict.html),
  naming the term
  ([\#41](https://github.com/pedrobtz/zuactglm/issues/41)).
- A
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  term can be fitted: it failed before fitting began. Its relativities
  enter as an offset of their logs, in the working response as well as
  the linear predictor, and in the intercept-only fit behind the penalty
  weights and λ_max, so a fit equals
  [`glm()`](https://rdrr.io/r/stats/glm.html) with that offset, in
  memory or streamed, on a path, in cross-validation and in
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md).
  The Tweedie power’s profile likelihood counts it too. Relativities
  must be positive and finite and name every level, `(missing)` included
  when the factor has missing values, or the fit is
  `zuactglm_error_data`.
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  still refuses a fit with a
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  term ([\#43](https://github.com/pedrobtz/zuactglm/issues/43)).
- [`predict()`](https://rdrr.io/r/stats/predict.html) includes the
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  relativities in every type: they are a rating factor of the tariff, so
  only the call’s `offset` (exposure) is left out.
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md)
  and
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  rank by and predict with them, and the predicted total of an
  unpenalised fit equals the observed total (D29,
  [\#46](https://github.com/pedrobtz/zuactglm/issues/46)).
- Fits are faster: the case study’s 50-λ path on freMTPL2 takes 11 s and
  its 5-fold cross-validation 50 s on four cores, down from 135 s and
  728 s. The linear predictor is computed in C, as are the means,
  working values and deviance of
  [`poisson()`](https://rdrr.io/r/stats/family.html) and
  `Gamma(link = "log")`. Each λ of a path or fold starts from the
  previous λ’s state. The accumulation over rows is about twice as fast
  and divides better across threads, and no IRLS step calls the BLAS,
  whose idle threads competed with the fit’s own. Results are unchanged
  up to the convergence tolerance, and still identical across thread
  counts and batch sizes
  ([\#39](https://github.com/pedrobtz/zuactglm/issues/39)).
- A factor level with no rows, declared but unused or left empty by
  dropped rows, now stays in the fit and is priced as another level: an
  empty
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  level joins the more exposed of its nearest levels with rows (the
  base’s side on a tie), and an empty
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
  level or
  [`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
  cell joins the base. `fit$empty_levels` lists them,
  [`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md)
  and
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  flag them in a new `empty` column,
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  writes their rows and lists them in the JSON, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) prices them. They
  used to make the solver fail or stall. A cross-validation fold whose
  training rows lack a level joins it the same way. A `base` with no
  rows, a term with fewer than two levels with rows, and an interaction
  with no cell with rows outside its bases are refused with
  `zuactglm_error_data`. The default base is now the most exposed level
  among the rows kept
  ([\#36](https://github.com/pedrobtz/zuactglm/issues/36)).
- Coordinate descent that does not converge within `inner_maxit` sweeps
  is now `zuactglm_error_converge`, as are an IRLS line search with no
  descent step and an intercept-only fit that does not converge; each
  used to return a fit short of its optimum without a word. The default
  `inner_maxit` is now 100 000 (was 1000, too few for ordinary fused and
  spline fits), each inner solve starts from the current coefficients,
  and
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  uses the fit’s own iteration limits
  ([\#37](https://github.com/pedrobtz/zuactglm/issues/37)).
- New data set `policies`: a simulated motor portfolio with known bands,
  built by the base-R script `inst/scripts/policies.R`, for the examples
  and the Get started vignette, which now runs on it
  ([\#10](https://github.com/pedrobtz/zuactglm/issues/10)).
- `lambda = "path"` and `lambda = "cv"` now fuse a
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term on adjacent differences, as a single λ does; they used to
  penalise each level against the base. λ_max is taken in the same
  basis, so the path starts with every penalised coefficient at zero
  ([\#35](https://github.com/pedrobtz/zuactglm/issues/35)).
- [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
  and so
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md),
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  and
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md),
  refit the right terms when a term ahead of a merged one is dropped;
  the later terms used to shift into the dropped term’s place
  ([\#38](https://github.com/pedrobtz/zuactglm/issues/38)).
- [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md)
  accepts an integer column
  ([\#34](https://github.com/pedrobtz/zuactglm/issues/34)).
- [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
  and so
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  and
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md),
  now work on a streamed fit: the batch source is called again and read
  through the same path as the fit, so the refit and the exported tariff
  are identical to the in-memory ones. A source that cannot be read
  again is refused with `zuactglm_error_data`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) on the refit’s
  `fit` now scores raw data when fused levels were collapsed or nominal
  levels merged with the base
  ([\#30](https://github.com/pedrobtz/zuactglm/issues/30)).
- [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  now fuses adjacent levels in level order whatever the base: with a
  base other than the first level the chain used to run from the base to
  the first non-base level, merging non-adjacent levels
  ([\#24](https://github.com/pedrobtz/zuactglm/issues/24)).
  [`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md)
  lists fused levels in level order. The IRLS line search now uses the
  same penalty scale as the inner solver, so it no longer stops short of
  the penalised optimum.
- [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  merges a nominal level the lasso set to zero with the base, and refits
  a model whose terms were all dropped as intercept-only.
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  aligns fused groups with their levels by name and flags lasso-zeroed
  nominal levels as merged with the base, with `NA` intervals rather
  than `[1, 1]`; a fully fused term gives relativities of 1 instead of
  an error ([\#25](https://github.com/pedrobtz/zuactglm/issues/25)).
- [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  records the formula itself when it was passed as a variable, writes
  valid JSON (every control character escaped, non-finite numbers as
  `null`) and UTF-8 files in any locale, and refuses level names with
  control characters. The row count and exposure come from the fit, and
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md)
  and
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  no longer need the training data to still exist
  ([\#27](https://github.com/pedrobtz/zuactglm/issues/27),
  [\#29](https://github.com/pedrobtz/zuactglm/issues/29)).
- The tariff’s coefficient hash is now FNV-1a-64 computed exactly, as
  documented, so a reviewer can reproduce it; the JSON names the
  algorithm ([\#28](https://github.com/pedrobtz/zuactglm/issues/28)).
- [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  refuses a fit whose link is not log, or that keeps a
  [`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
  [`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
  or
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  term, with `zuactglm_error_data` before writing anything: the exported
  tables price as base rate x product of relativities, which those fits
  break ([\#26](https://github.com/pedrobtz/zuactglm/issues/26)).
- [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  is now the ordered Lorenz Gini: observed losses against exposure, rows
  sorted by predicted rate. It reads the holdout’s outcomes, so it can
  rank models, and it runs in O(n log n) time and O(n) memory, so it
  scores large holdouts.
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
  [`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
  and
  [`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md)
  take an `exposure` argument, by default `exp(offset)` for a log-link
  fit with an offset; the fit’s weights are no longer treated as
  exposure, and lift’s `predicted` column is expected counts, offset
  included. The tariff’s `exposure` field is the kept rows’
  `sum(exp(offset))`
  ([\#29](https://github.com/pedrobtz/zuactglm/issues/29)).
- [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  cuts the offset to the kept rows when computing standard errors, so
  Gaussian, Gamma and Tweedie fits with dropped rows get the right
  dispersion ([\#31](https://github.com/pedrobtz/zuactglm/issues/31)).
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
