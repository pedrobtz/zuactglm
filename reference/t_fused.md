# A fused (ordered) factor term

Adjacent levels in level order are coded as cumulative differences δ, so
a lasso penalty on δ merges adjacent levels (split coding, §4.2).

## Usage

``` r
t_fused(
  f,
  monotone = c("none", "increasing", "decreasing"),
  penalty = c("lasso", "none"),
  weight = 1,
  base = NULL
)
```

## Arguments

- f:

  ordered factor, evaluated in `data`. Missing values become a
  `(missing)` level.

- monotone:

  `"none"` (default), `"increasing"` (δ \>= 0) or `"decreasing"` (δ \<=
  0).

- penalty:

  `"lasso"` (default) or `"none"`.

- weight:

  penalty multiplier for the term.

- base:

  base level; the most-exposed level by default. It must have rows in
  the fit.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.
