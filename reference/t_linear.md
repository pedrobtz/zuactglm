# A linear term

A linear term

## Usage

``` r
t_linear(
  x,
  penalty = "none",
  weight = 1,
  na = c("error", "level"),
  bound = c("none", "positive", "negative")
)
```

## Arguments

- x:

  numeric variable, evaluated in `data`.

- penalty:

  `"none"` (default), `"lasso"` or `"ridge"`: one of them, a mix of the
  two is not offered. Both act on the standardised coefficient unless
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  says `scale = FALSE`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

- na:

  `"error"` (default) refuses missing values; `"level"` adds an
  indicator column for them when the fit's data has one, priced for
  every later missing value; the term's own column takes such a row as
  0.

- bound:

  `"none"` (default), `"positive"` (coefficient \>= 0) or `"negative"`
  (coefficient \<= 0).

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.

## See also

Other terms:
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)

## Examples

``` r
fit <- act_fit(claims ~ t_linear(bonus_malus), family = poisson(),
  offset = log(exposure), data = policies)
fit$coefficients
#> (Intercept) bonus_malus 
#>  -2.4997993   0.0090015 
```
