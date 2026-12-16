# Relativities per level of a factor term

The published relativities come from the unpenalised refit on the
selected structure (D5), so `relativity` is
[`exp()`](https://rdrr.io/r/base/Log.html) of the refit coefficient
against the base level for a log link (on the response scale in general:
`linkinv(intercept + coef) / linkinv(intercept)`). `interval = "refit"`,
the only value in v0.1.0 (D15), gives Wald intervals from the refit's
standard errors, conditional on the selected structure. Levels merged
with the base carry `merged_with_base = TRUE` and `NA` intervals — a
flag, not a zero-width interval. A level with no rows in the fit has
`empty = TRUE` and the relativity of the level it joined (see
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

  name (as deparsed in the formula) or index of a
  [`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
  or
  [`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
  term of the fit.

- interval:

  `"refit"` only, in v0.1.0 (D15).

## Value

A data frame with one row per level: `variable`, `level`, `relativity`,
`se`, `lower`, `upper`, `group`, `base`, `merged_with_base`, `empty`.
