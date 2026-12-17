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

  `"none"` (default), `"lasso"` or `"ridge"`, towards the base: one of
  them, a mix of the two is not offered. Both act on the standardised
  coefficient unless
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  says `scale = FALSE`.

- weight:

  penalty multiplier for the term: one finite number \>= 0, 0 leaving
  the term unpenalised.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
