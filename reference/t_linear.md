# A linear term

A linear term

## Usage

``` r
t_linear(
  x,
  penalty = "none",
  weight = 1,
  na = c("error", "level"),
  bound = c("none", "positive", "negative")
)
```

## Arguments

- x:

  numeric variable, evaluated in `data`.

- penalty:

  `"none"`, `"lasso"` or `"ridge"`.

- weight:

  penalty multiplier for the term.

- na:

  `"error"` (default) refuses missing values; `"level"` adds an
  indicator column for them.

- bound:

  `"none"` (default), `"positive"` (coefficient \>= 0) or `"negative"`
  (coefficient \<= 0).

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
