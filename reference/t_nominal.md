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

  `"none"` in v0.1.0's unpenalised path.

- weight:

  penalty multiplier for the term.

- base:

  base level; the most-exposed level other than `(missing)` by default.
  It must have rows in the fit.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
