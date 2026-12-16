# Level groups of a fit

For each
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
term, the adjacent level merges: a δ set to zero by the lasso is a
`"lasso"` merge, a step held at zero by a monotone bound is a
`"constraint"` tie. Monotone
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
terms report coefficient pairs tied by the bound. The two are shown
apart because they mean different things to a reviewer (§6.6).

## Usage

``` r
act_groups(fit)
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

## Value

A list with one data frame per fused or monotone-spline term.

## Details

Fused rows are in level order. `group` numbers the runs of adjacent
levels with equal coefficients; `type` says how a level relates to its
neighbour toward the base (`"base"` for the base itself).
