# The penalty path of a fit

The penalty path of a fit

## Usage

``` r
act_path(fit)
```

## Arguments

- fit:

  an `act_fit` object fitted with `lambda = "path"` or `"cv"`.

## Value

A list with `lambda`, `deviance` (the model's deviance at each
\\\lambda\\, as [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
reports it), `objective` (the penalised objective the fit minimises, the
deviance plus twice the penalty) and the coefficient matrix (rows =
coefficients, columns = \\\lambda\\), class `act_path`.
