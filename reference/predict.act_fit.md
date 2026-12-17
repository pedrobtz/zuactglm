# Predict from an `act_fit` model

Predict from an `act_fit` model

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
  A numeric term with `na = "level"` keeps the fit's missing-value
  indicator whether or not `newdata` has a missing value, and a missing
  value of a term whose fit had none is refused. A column a term reads
  that `newdata` lacks is refused with `zuactglm_error_data` naming the
  term; zero rows give `numeric(0)`.

- type:

  `"link"` (default), `"response"` or `"relativity"`. The relativity
  scale is the response prediction divided by the base rate
  `exp(intercept)`, so a rate is the base rate times the product of the
  term relativities. It needs a log link: under another link the ratio
  is not a product of relativities, and `"relativity"` is refused with
  `zuactglm_error_data`; `"link"` and `"response"` serve every link.

  The prediction is the rate per unit exposure: the call's `offset` is
  left out, but a
  [`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
  term is a rating factor of the tariff, so its relativities are
  included in every type (`"link"` adds their logs, `"relativity"`
  includes the fixed factor's relativity).

- ...:

  unused.

## Value

Numeric vector of predictions, one per row of `newdata`.

## See also

Other fitting:
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md),
[`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md),
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md)

## Examples

``` r
fit <- act_fit(claims ~ t_nominal(region) + t_linear(bonus_malus),
  family = poisson(), offset = log(exposure), data = policies)
new <- head(policies)
predict(fit, new, type = "response")
#> [1] 0.1347787 0.1240106 0.1240106 0.2125873 0.2136947 0.1347787
predict(fit, new, type = "relativity")
#> [1] 1.703052 1.566987 1.566987 2.686235 2.700227 1.703052
```
