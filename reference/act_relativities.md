# Relativities per level of a factor term

The published relativities come from the unpenalised refit on the
selected structure, not from the shrunken penalised fit, so `relativity`
is [`exp()`](https://rdrr.io/r/base/Log.html) of the refit coefficient
against the base level. A relativity needs a log link: under any other
link `linkinv(intercept + coef) / linkinv(intercept)` changes with the
other terms' levels and the offset, so it is not a relativity, and its
delta-method interval can be reversed. A fit with another link is
refused with `zuactglm_error_data`, as
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
refuses it;
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
gives its link-scale Wald coefficients, `se` and `vcov`.
`interval = "refit"`, the only value this version offers, gives Wald
intervals from the refit's standard errors, conditional on the selected
structure. Levels merged with the base carry `merged_with_base = TRUE`
and `NA` intervals — a flag, not a zero-width interval. A level with no
rows in the fit has `empty = TRUE` and the relativity of the level it
joined (see
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)):
an empty nominal level is merged with the base.

## Usage

``` r
act_relativities(fit, term, interval = "refit")
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

- term:

  name or index of a
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
  or
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term of the fit. The name is the term's expression as one line of text
  (as in the coefficient names), matched among the fit's nominal and
  fused terms only, so an interaction of the same variable does not hide
  it.

- interval:

  `"refit"`, the only value this version offers: Wald intervals from the
  refit.

## Value

A data frame with one row per level: `variable`, `level`, `relativity`,
`se`, `lower`, `upper`, `group`, `base`, `merged_with_base`, `empty`.

## Details

The `fit` of an
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
estimates its collapsed terms on groups; its table still has a row per
raw level, with the fit's base and empty levels, so it is the table of
the fit it was refitted from.

## See also

Other pricing:
[`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md),
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md),
[`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)

## Examples

``` r
fit <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20)
act_relativities(fit, "region")
#>   variable   level relativity         se     lower     upper group  base
#> 1   region   north  1.0000000 0.00000000        NA        NA     1  TRUE
#> 2   region   south  1.0000000 0.00000000        NA        NA     1 FALSE
#> 3   region    east  1.3478772 0.08670684 1.1882118 1.5289976     2 FALSE
#> 4   region    west  1.0778796 0.07535495 0.9398585 1.2361696     3 FALSE
#> 5   region central  0.7497809 0.06633515 0.6304146 0.8917487     4 FALSE
#> 6   region islands  1.0000000 0.00000000        NA        NA     1 FALSE
#>   merged_with_base empty
#> 1            FALSE FALSE
#> 2             TRUE FALSE
#> 3            FALSE FALSE
#> 4            FALSE FALSE
#> 5            FALSE FALSE
#> 6             TRUE FALSE
```
