# Gini index of the predictions on data

The weighted Gini of the predicted claim cost \`predict(type =
"response")

- exposure\`, with the fit's weights as exposures — the concentration of
  the predicted loss distribution on held-out data.

## Usage

``` r
act_gini(fit, data)
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

- data:

  data frame scored with
  [`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md).

## Value

The Gini index, a single number in \[0, 1).
