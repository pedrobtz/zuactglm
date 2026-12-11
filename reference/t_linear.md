# A linear term

A linear term

## Usage

``` r
t_linear(x, penalty = "none", weight = 1, na = c("error", "level"))
```

## Arguments

- x:

  numeric variable, evaluated in `data`.

- penalty:

  `"none"` in v0.1.0's unpenalised path; lasso/ridge arrive with the
  penalised solver.

- weight:

  penalty multiplier for the term.

- na:

  `"error"` (default) refuses missing values; `"level"` adds an
  indicator column for them.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
