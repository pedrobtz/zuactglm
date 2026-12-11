# A P-spline term on a numeric variable

A cubic B-spline basis (default knots at quantiles) with a
second-difference ridge penalty.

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

  penalty multiplier for the term.

- knots:

  optional full knot vector passed to
  [`splines::splineDesign()`](https://rdrr.io/r/splines/splineDesign.html);
  default places interior knots at quantiles.

- na:

  `"error"` (default) refuses missing values; `"level"` adds an
  indicator column for them.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
