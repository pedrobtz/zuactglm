# An interaction of two factors

An interaction of two factors

## Usage

``` r
t_inter(f, g, penalty = "none", weight = 1)
```

## Arguments

- f, g:

  factors, evaluated in `data`. Missing values become a `(missing)`
  level.

- penalty:

  `"none"` in v0.1.0's unpenalised path.

- weight:

  penalty multiplier for the term.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
