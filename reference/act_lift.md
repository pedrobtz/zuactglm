# Lift and double-lift tables

Rows of `data` are sorted by predicted response, largest first, and
split into `g` near-equal groups. The lift of a group is its observed
claim rate over its exposure, divided by the overall rate
`(sum(y) / sum(exposure))`. The double lift crosses those groups with
the levels of the first factor term of the fit.

## Usage

``` r
act_lift(fit, data, g = 10L)
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

- data:

  data frame scored with
  [`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md);
  the response and weights are taken from the fit's call.

- g:

  number of groups (\>= 2, \<= nrow(data)).

## Value

A list: `lift`, a data frame with `group`, `n`, `exposure`, `observed`,
`predicted` and `lift`; and `double_lift`, a `g` x levels matrix of cell
lifts (`NA` where a cell has no exposure).
