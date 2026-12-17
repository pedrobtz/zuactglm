# Lift and double-lift tables

Rows of `data` are sorted by predicted rate
(`predict(type = "response")`, per unit of exposure), largest first, and
split into `g` groups of near-equal row counts: row i of n falls in
group `ceiling(i * g / n)`. Rows with the same predicted rate are never
split, as in
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md):
a block of tied rows goes wholly to the group of its middle row, so the
table does not depend on the order of the rows. Ties make the groups
unequal, and a group with no rows (more groups than a factor-only model
has distinct rates, say) has zero counts and an `NA` lift. The lift of a
group is its observed claim rate, observed response over exposure,
divided by the overall rate. The double lift crosses those groups with
the levels of the first factor term of the fit.

## Usage

``` r
act_lift(fit, data, g = 10L, exposure = NULL)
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

- g:

  number of groups (\>= 2, \<= nrow(data)).

- exposure:

  optional exposure per row, evaluated in `data` like
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)'s
  `offset`: finite, non-negative, with a positive total.

## Value

A list: `lift`, a data frame with `group`, `n`, `exposure`, `observed`,
`predicted` and `lift`; and `double_lift`, a `g` x levels matrix of cell
lifts (`NA` where a cell has no exposure).

## Details

Exposure is `exposure` when given. Otherwise it is `exp(offset)` for a
log-link fit with an offset (the usual `offset = log(exposure)`), and 1
per row for any other fit. The fit's weights are not exposure. The
response is taken as each row's total (a claim count or amount), and
`predicted` is the expected total, offset included. For a binomial
response `cbind(successes, failures)` that total is the successes and
`predicted` the trials times the predicted probability; pass
`exposure = successes + failures` for rates per trial.
