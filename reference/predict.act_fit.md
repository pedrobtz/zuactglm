# Predict from an act_fit model

Predict from an act_fit model

## Usage

``` r
# S3 method for class 'act_fit'
predict(object, newdata, type = c("link", "response", "relativity"), ...)
```

## Arguments

- object:

  an `act_fit` object.

- newdata:

  data frame with the same variables as the fit. Factor levels unseen in
  the fit are refused with `zuactglm_error_data`; a declared level that
  had no rows in the fit is predicted as the level it joined (see
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)).

- type:

  `"link"` (default), `"response"` or `"relativity"`. The relativity
  scale is the response prediction divided by the base rate
  `linkinv(intercept)`, so a rate is the base rate times the product of
  the term relativities (§5.3).

- ...:

  unused.

## Value

Numeric vector of predictions, one per row of `newdata`.
