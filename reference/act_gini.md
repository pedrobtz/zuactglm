# Gini index of the predictions on data

The ordered Lorenz Gini: rows are sorted by predicted rate, lowest
first, and the cumulative share of observed losses (the response) is set
against the cumulative share of exposure. The Gini is twice the area
between the line of equality and that curve. It is 0 for a model that
ranks no better than chance, positive when it ranks the risks that turn
out costlier higher, and negative when it ranks them the wrong way. Rows
tied on the prediction count as one block. Exposure is as in
[`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md).

## Usage

``` r
act_gini(fit, data, exposure = NULL)
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

- data:

  data frame scored with
  [`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md);
  the response and offset are taken from the fit's call and evaluated in
  `data`, and an offset that does not give one number per row is
  refused, never recycled.

- exposure:

  optional exposure per row, evaluated in `data` like
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)'s
  `offset`: finite, non-negative, with a positive total.

## Value

The Gini index, a single number in (-1, 1).

## See also

Other pricing:
[`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md),
[`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md),
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)

## Examples

``` r
train <- policies[policies$policy_id %% 5 != 0, ]
test <- policies[policies$policy_id %% 5 == 0, ]
fit <- act_fit(claims ~ t_fused(driver_age) + t_nominal(region),
  family = poisson(), offset = log(exposure), data = train)
act_gini(fit, test)
#> [1] 0.1785983
```
