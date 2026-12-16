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

  ordered factor, evaluated in `data`, whose declared levels and their
  order are kept (an unordered factor is taken in its level order).
  Missing values become a `(missing)` level.

- monotone:

  `"none"` (default), `"increasing"` (δ \>= 0) or `"decreasing"` (δ \<=
  0).

- penalty:

  `"lasso"` (default) or `"none"`.

- weight:

  penalty multiplier for the term.

- base:

  base level; the most-exposed level other than `(missing)` by default.
  It must have rows in the fit, and cannot be `(missing)`.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas.

## Details

A missing value is not a value of the order. It becomes a `(missing)`
level placed after the declared levels but kept out of the chain of
adjacent levels (D28): its own step γ, the difference from the base, is
lassoed like the other steps, so `(missing)` merges with the base or
with no level, and no monotone bound applies to it. When the fit's data
has no missing value, `(missing)` is not a level of the fit and
[`predict()`](https://rdrr.io/r/stats/predict.html) refuses a missing
value with `zuactglm_error_data`.
