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
  inner_tol = 1e-12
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

- data:

  data frame the terms and offset are evaluated in.

- offset:

  offset on the link scale, e.g. `log(exposure)`.

- weights:

  prior weights. Rows with zero weight or a non-finite offset are
  dropped and counted in the fit.

- max_coef:

  maximum number of coefficients, refused with `zuactglm_error_size`
  before any allocation.

- lambda:

  penalty level; 0 (default) is the unpenalised fit.

- maxit:

  maximum IRLS iterations; non-convergence is `zuactglm_error_converge`.

- tol:

  relative deviance change for convergence.

- inner_maxit:

  maximum coordinate-descent sweeps per inner step.

- inner_tol:

  coordinate-descent step tolerance.

## Value

An `act_fit` object.
