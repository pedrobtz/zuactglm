# Export a tariff

Writes one CSV table per factor term of the fit (variable, level, merged
group, relativity, s.e. and refit interval — exactly what
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
returns), a `base_rate.csv`, and one JSON document `tariff.json` that
also records the package version, family, formula, λ, the kept training
rows' count and total exposure (the sum of `exp(offset)` over them, so
the row count when there is no offset), the base rate, the exported
coefficients and a hash of the coefficient vector, and per term the
levels that had no rows in the fit (`empty_levels`). Each table has a
row for every level of the factor, an empty one priced as the level it
joined (see
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md))
and flagged in its `empty` column. The tables and base rate come from
the unpenalised refit on the selected structure (D5), so a rating engine
can reprice from the tables alone: rate = base rate x product of the
term relativities. That holds for a log link and factor terms only: a
fit with another link, or with a surviving
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
or
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
term, is refused. Files are UTF-8 whatever the session's locale; a level
name with a control character is refused, as no CSV reader keeps it
intact. Numbers are written with 17 significant digits, which any
correctly rounded reader turns back into the same doubles; R's own
[`utils::read.csv()`](https://rdrr.io/r/utils/read.table.html) does so
only on builds whose long double has a 64-bit mantissa, and can be one
unit in the last place off elsewhere (arm64 macOS, builds without long
double).

## Usage

``` r
act_tariff(fit, path)
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

- path:

  directory to write into; created if missing.

## Value

Invisibly, a list with the written `files` and the JSON `document`.
