# A fixed term: relativities set outside the model

A fixed term: relativities set outside the model

## Usage

``` r
t_fixed(f, relativities)
```

## Arguments

- f:

  factor, evaluated in `data`.

- relativities:

  named numeric vector of relativities per level of `f`.

## Value

An `act_term` object for use inside
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
formulas. Enters the model as an offset, never as estimated columns.
