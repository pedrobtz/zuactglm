# A fixed term: relativities set outside the model

A fixed term: relativities set outside the model

## Usage

``` r
t_fixed(f, relativities)
```

## Arguments

- f:

  factor, evaluated in `data`. Missing values become a `(missing)`
  level.

- relativities:

  named numeric vector of positive, finite relativities, one for every
  level of `f` (and for `(missing)` when `f` has missing values).

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas. Enters the model as an offset of `log(relativities)`, never as
estimated columns, so it adds no coefficient and no penalty.
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)
includes its relativities, as they are a rating factor of the tariff.

## See also

Other terms:
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)

## Examples

``` r
# Region relativities set from outside the model
region_rel <- c(north = 1, south = 1, east = 1.3, west = 1,
  central = 0.75, islands = 1)
fit <- act_fit(claims ~ t_fixed(region, region_rel) + t_linear(bonus_malus),
  family = poisson(), offset = log(exposure), data = policies)
fit$coefficients
#>  (Intercept)  bonus_malus 
#> -2.512196671  0.008973251 
```
