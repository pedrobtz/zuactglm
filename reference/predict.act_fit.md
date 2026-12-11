# Predict from an act_fit model

Predict from an act_fit model

## Usage

``` r
# S3 method for class 'act_fit'
predict(object, newdata, type = c("link", "response"), ...)
```

## Arguments

- object:

  an `act_fit` object.

- newdata:

  data frame with the same variables as the fit. Factor levels unseen in
  the fit are refused with `zuactglm_error_data`.

- type:

  `"link"` (default) or `"response"`.

- ...:

  unused.

## Value

Numeric vector of predictions, one per row of `newdata`.
