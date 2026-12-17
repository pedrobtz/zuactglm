# A nominal (unordered) factor term

A nominal (unordered) factor term

## Usage

``` r
t_nominal(f, penalty = "none", weight = 1, base = NULL)
```

## Arguments

- f:

  factor, evaluated in `data`. Missing values become a `(missing)`
  level, an ordinary level placed after the declared ones.

- penalty:

  `"none"` (default), `"lasso"` or `"ridge"`, towards the base: one of
  them, a mix of the two is not offered. Both act on the standardised
  coefficient unless
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  says `scale = FALSE`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

- base:

  base level; the most-exposed level other than `(missing)` by default.
  It must have rows in the fit.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
