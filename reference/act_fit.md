# Fit a generalised linear model

IRLS over terms built from
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
and
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
matching [`stats::glm()`](https://rdrr.io/r/stats/glm.html) for the
corresponding `stats` families when `lambda = 0`.

## Usage

``` r
act_fit(
  formula,
  family = stats::gaussian(),
  data,
  offset = NULL,
  weights = NULL,
  max_coef = 4000,
  lambda = 0,
  maxit = 50,
  tol = 1e-12,
  inner_maxit = 1000L,
  inner_tol = 1e-12,
  nlambda = 100L,
  lambda.min.ratio = 0.01,
  group = NULL,
  k = 10L,
  rule = c("min", "1se"),
  start = NULL,
  threads = NULL
)
```

## Arguments

- formula:

  terms of `t_*()` constructors, e.g. `y ~ t_linear(x) + t_nominal(f)`.

- family:

  a `stats` family ([`poisson()`](https://rdrr.io/r/stats/family.html),
  [`gaussian()`](https://rdrr.io/r/stats/family.html),
  [`binomial()`](https://rdrr.io/r/stats/family.html),
  [`Gamma()`](https://rdrr.io/r/stats/family.html)) or
  [`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md).
  A Tweedie power of `NULL` is chosen by profile likelihood over a grid
  on (1, 2) (D9).

- data:

  data frame the terms and offset are evaluated in, or a function
  returning a list of batches (data frames, or arrow record batches when
  zuarrow is installed).
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  and
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  call the function again, so it must yield the same rows each time.

- offset:

  offset on the link scale, e.g. `log(exposure)`.

- weights:

  prior weights. Rows with zero weight or a non-finite offset are
  dropped and counted in the fit.

- max_coef:

  maximum number of coefficients, refused with `zuactglm_error_size`
  before any allocation.

- lambda:

  penalty level; 0 (default) is the unpenalised fit, `"path"` fits the
  whole λ path, `"cv"` selects λ by grouped cross-validation (needs
  `group`).

- maxit:

  maximum IRLS iterations; non-convergence is `zuactglm_error_converge`.

- tol:

  relative deviance change for convergence.

- inner_maxit:

  maximum coordinate-descent sweeps per inner step.

- inner_tol:

  coordinate-descent step tolerance.

- nlambda:

  number of λ values on the path.

- lambda.min.ratio:

  smallest λ as a fraction of λ_max on the path.

- group:

  group key for `lambda = "cv"`; all rows of a group land in one fold
  ([`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md)).

- k:

  number of folds for `lambda = "cv"`.

- rule:

  `"min"` (default) picks the λ with minimum out-of-fold deviance,
  `"1se"` the largest within one standard error.

- start:

  optional starting coefficient vector (warm start).

- threads:

  worker threads for the C accumulation (D14); defaults to the option
  `zuactglm.threads`, else the OpenMP maximum capped by
  `OMP_THREAD_LIMIT`, `_R_CHECK_LIMIT_CORES_` and forked children.
  Results are bit-identical at any thread count.

## Value

An `act_fit` object; with `lambda = "path"` or `"cv"` it carries the
path and CV results (see
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md)).
