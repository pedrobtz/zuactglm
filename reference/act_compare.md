# Compare two model versions

Per level of every factor term the two fits share, the relativity under
each model (from
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md))
and a status: `"unchanged"` when they agree, `"moved"` otherwise.
Identical models report no change. A shared term whose two tables have
no level in common has no rows.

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
  [`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md).

## Value

A list: `changes`, a data frame with `variable`, `level`, `old`, `new`,
`ratio` and `status`; and `gini`, the named pair of
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md)
values on `data`.
