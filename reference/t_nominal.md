# A nominal (unordered) factor term

A nominal (unordered) factor term

## Usage

``` r
t_nominal(f, penalty = "none", weight = 1, base = NULL)
```

## Arguments

- f:

  factor, evaluated in `data`. Missing values become a `(missing)`
  level, an ordinary level placed after the declared ones.

- penalty:

  `"none"` (default), `"lasso"` or `"ridge"`, towards the base: one of
  them, a mix of the two is not offered. Both act on the standardised
  coefficient unless
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  says `scale = FALSE`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

- base:

  base level; the most-exposed level other than `(missing)` by default.
  It must have rows in the fit.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.

## See also

Other terms:
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)

## Examples

``` r
# The lasso merges regions with the base, north
fit <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20)
fit$coefficients
#>    (Intercept)   region south    region east    region west region central 
#>    -1.90933181     0.00000000     0.26815639     0.03908334    -0.25292522 
#> region islands 
#>     0.00000000 
```
