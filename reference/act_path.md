# The λ path of a fit

The λ path of a fit

## Usage

``` r
act_path(fit)
```

## Arguments

- fit:

  an `act_fit` object fitted with `lambda = "path"` or `"cv"`.

## Value

A list with `lambda`, `deviance` and the coefficient matrix (rows =
coefficients, columns = λ), class `act_path`.
