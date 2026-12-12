# Export a tariff

Writes one CSV table per factor term of the fit (variable, level, merged
group, relativity, s.e. and refit interval — exactly what
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
returns), a `base_rate.csv`, and one JSON document `tariff.json` that
also records the package version, family, formula, λ, the kept training
rows' count and total exposure (the sum of the fit's weights), the base
rate, the exported coefficients and a hash of the coefficient vector.
The tables and base rate come from the unpenalised refit on the selected
structure (D5), so a rating engine can reprice from the tables alone:
rate = base rate x product of the term relativities.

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
