# An interaction of two factors

An interaction of two factors

## Usage

``` r
t_inter(f, g, penalty = "none", weight = 1)
```

## Arguments

- f, g:

  factors, evaluated in `data`. Missing values become a `(missing)`
  level.

- penalty:

  `"none"` (default), `"lasso"` or `"ridge"`, towards the base: one of
  them, a mix of the two is not offered. Both act on the standardised
  coefficient unless
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  says `scale = FALSE`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.

## See also

Other terms:
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md),
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)

## Examples

``` r
fit <- act_fit(claims ~ t_inter(region, driver_age, penalty = "ridge"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 5)
head(fit$coefficients)
#>                   (Intercept) region:driver_age south:18-20 
#>                   -1.93954090                    0.88115101 
#> region:driver_age south:21-23 region:driver_age south:24-26 
#>                    0.59944870                    0.78385450 
#> region:driver_age south:27-29 region:driver_age south:30-34 
#>                    0.42774218                    0.03075304 
```
