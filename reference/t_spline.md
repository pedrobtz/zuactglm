# A P-spline term on a numeric variable

A cubic B-spline basis (default knots at quantiles) with a
second-difference ridge penalty on the B-spline coefficients. The first
basis column is dropped, its coefficient 0, as the basis sums to one and
the intercept carries the level. The ridge is scaled for the whole term
by the mean variance of its basis columns in the fit's data, so that one
`lambda` means a similar strength on every spline, unless
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
says `scale = FALSE`.

## Usage

``` r
t_spline(
  x,
  df = 5,
  monotone = c("none", "increasing", "decreasing"),
  penalty = c("ridge", "none"),
  weight = 1,
  knots = NULL,
  na = c("error", "level")
)
```

## Arguments

- x:

  numeric variable, evaluated in `data`.

- df:

  number of B-spline basis columns (\>= 4).

- monotone:

  `"none"` (default), `"increasing"` or `"decreasing"` on the fitted
  curve (first differences of the coefficients bounded).

- penalty:

  `"ridge"` (default) or `"none"`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

- knots:

  optional full knot vector passed to
  [`splines::splineDesign()`](https://rdrr.io/r/splines/splineDesign.html),
  finite and taken in sorted order; the default places the boundary
  knots at the range of the fit's values and the interior knots at their
  quantiles. Those knots must be distinct: values tied on too few points
  for `df` (most of them 0, say) repeat a quantile, and the fit is
  refused with `zuactglm_error_data`, naming the term; a smaller `df` or
  `knots =` fits it. Every value of the fit must lie within the boundary
  knots, or the fit is refused with `zuactglm_error_data`.

- na:

  `"error"` (default) refuses missing values; `"level"` adds an
  indicator column for them when the fit's data has one, priced for
  every later missing value. The knots come from the observed values,
  and a missing value is placed at the lower boundary knot, where the
  curve is 0, so the indicator is the whole of its effect.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.

## Details

Beyond the boundary knots the curve is held at its value at the nearer
one: [`predict()`](https://rdrr.io/r/stats/predict.html) prices a value
above the fit's range as the range's maximum and one below it as its
minimum, so a monotone curve stays monotone.

## See also

Other terms:
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)

## Examples

``` r
fit <- act_fit(claims ~ t_spline(vehicle_age, monotone = "decreasing"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 1)
fit$coefficients
#>    (Intercept) vehicle_age[1] vehicle_age[2] vehicle_age[3] vehicle_age[4] 
#>    -1.48711223    -0.06973715    -0.52582255    -0.69141753    -0.94567054 
```
