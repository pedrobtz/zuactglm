# Compare two model versions

Per level of every factor term the two fits share, the relativity under
each model and a status: `"unchanged"` when they agree, `"moved"`
otherwise. Identical models report no change. A shared term whose two
tables have no level in common has no rows.

## Usage

``` r
act_compare(old, new, data, exposure = NULL)
```

## Arguments

- old, new:

  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  objects.

- data:

  data frame both are scored on for the Gini comparison.

- exposure:

  optional exposure per row, as in
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
  used for both Ginis.

## Value

A list: `changes`, a data frame with `variable`, `level`, `old`, `new`
(on the old base), `ratio` and `status`; and `gini`, the named pair of
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
values on `data` at the one exposure.

## Details

The relativities are the published ones, from each fit's unpenalised
refit
([`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)),
so both fits need a log link: a fit with another is refused with
`zuactglm_error_data`. The new fit's are put on the old fit's base:
divided by the new relativity of the old base level, when the new table
has that level, so two fits that price alike on different bases report
no change. The Ginis are those of the fits as given, scored by
[`predict()`](https://rdrr.io/r/stats/predict.html) as
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
scores them, both on one exposure: `exposure` when given, else the old
fit's default (see
[`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md)),
so the pair differs only by the fits' rankings.

## See also

Other pricing:
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md),
[`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md),
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)

## Examples

``` r
old <- act_fit(claims ~ t_nominal(region), family = poisson(),
  offset = log(exposure), data = policies)
new <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20)
act_compare(old, new, policies)
#> $changes
#>          variable   level       old       new     ratio    status
#> region.1   region   north 1.0000000 1.0000000 1.0000000 unchanged
#> region.2   region   south 1.0089861 1.0000000 0.9910939     moved
#> region.3   region    east 1.3535120 1.3478772 0.9958369     moved
#> region.4   region    west 1.0823857 1.0778796 0.9958369     moved
#> region.5   region central 0.7529154 0.7497809 0.9958369     moved
#> region.6   region islands 1.0078602 1.0000000 0.9922011     moved
#> 
#> $gini
#>        old        new 
#> 0.07575830 0.07504507 
#> 
```
