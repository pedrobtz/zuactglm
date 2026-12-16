# A fixed term: relativities set outside the model

A fixed term: relativities set outside the model

## Usage

``` r
t_fixed(f, relativities)
```

## Arguments

- f:

  factor, evaluated in `data`. Missing values become a `(missing)`
  level.

- relativities:

  named numeric vector of positive, finite relativities, one for every
  level of `f` (and for `(missing)` when `f` has missing values).

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas. Enters the model as an offset of `log(relativities)`, never as
estimated columns, so it adds no coefficient and no penalty.
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)
includes its relativities, as they are a rating factor of the tariff.
