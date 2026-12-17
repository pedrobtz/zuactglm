# A fused (ordered) factor term

Adjacent levels in level order are coded as cumulative differences
\\\delta\\, so a lasso penalty on \\\delta\\ merges adjacent levels: a
step set to zero gives the two levels one relativity.

## Usage

``` r
t_fused(
  f,
  monotone = c("none", "increasing", "decreasing"),
  penalty = c("lasso", "none"),
  weight = 1,
  base = NULL
)
```

## Arguments

- f:

  ordered factor, evaluated in `data`, whose declared levels and their
  order are kept (an unordered factor is taken in its level order). A
  character vector, which declares no order, is refused with
  `zuactglm_error_data`
  ([`factor()`](https://rdrr.io/r/base/factor.html) would sort it
  alphabetically, so `"5-10"` would follow `"20-30"`);
  [`predict()`](https://rdrr.io/r/stats/predict.html) reads one against
  the fit's levels. Missing values become a `(missing)` level.

- monotone:

  `"none"` (default), `"increasing"` (\\\delta \ge 0\\) or
  `"decreasing"` (\\\delta \le 0\\).

- penalty:

  `"lasso"` (default) or `"none"`; the lasso is on the steps \\\delta\\,
  each scaled by its two levels' shares unless
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  says `scale = FALSE`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

- base:

  base level; the most-exposed level other than `(missing)` by default.
  It must have rows in the fit, and cannot be `(missing)`.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.

## Details

A missing value is not a value of the order. It becomes a `(missing)`
level placed after the declared levels but kept out of the chain of
adjacent levels: its own step \\\gamma\\, the difference from the base,
is lassoed like the other steps, so `(missing)` merges with the base or
with no level, and no monotone bound applies to it. When the fit's data
has no missing value, `(missing)` is not a level of the fit and
[`predict()`](https://rdrr.io/r/stats/predict.html) refuses a missing
value with `zuactglm_error_data`.

## See also

Other terms:
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)

## Examples

``` r
fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20)
act_groups(fit)
#> $driver_age
#>             term level coefficient group       type empty
#> 18-20 driver_age 18-20   0.7431728     1 constraint FALSE
#> 21-23 driver_age 21-23   0.7431728     1       free FALSE
#> 24-26 driver_age 24-26   0.5141135     2 constraint FALSE
#> 27-29 driver_age 27-29   0.5141135     2       free FALSE
#> 30-34 driver_age 30-34   0.0000000     3 constraint FALSE
#> 35-39 driver_age 35-39   0.0000000     3 constraint FALSE
#> 40-44 driver_age 40-44   0.0000000     3       base FALSE
#> 45-49 driver_age 45-49   0.0000000     3 constraint FALSE
#> 50-54 driver_age 50-54  -0.1559175     4       free FALSE
#> 55-59 driver_age 55-59  -0.1676380     5       free FALSE
#> 60-64 driver_age 60-64  -0.2068104     6       free FALSE
#> 65+   driver_age   65+  -0.2068104     6 constraint FALSE
#> 
```
