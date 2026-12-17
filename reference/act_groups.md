# Level groups of a fit

For each
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
term, the adjacent level merges: a \\\delta\\ set to zero by the lasso
is a `"lasso"` merge, a step held at zero by a monotone bound is a
`"constraint"` tie. Monotone
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
terms report coefficient pairs tied by the bound. The two are shown
apart because they mean different things to a reviewer.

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

A list with one data frame per
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
term and per
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
term with a `monotone` bound, in the formula's order, named by each
term's label (its variable's expression as one line of text, as in the
coefficient names), which is also the data frame's `term` column; an
empty named list for a fit with neither. A fused term's has `term`,
`level`, `coefficient`, `group`, `type` and `empty`. A monotone spline's
has `term`, `index`, `coefficient`, `first_diff` (the step from the
previous B-spline coefficient, the first from the dropped first
coefficient, 0) and `type` (`"constraint"` where the bound holds the
step at zero, else `"free"`).

## Details

Fused rows are in level order. `group` numbers the runs of adjacent
levels with equal coefficients; `type` says how a level relates to its
neighbour toward the base (`"base"` for the base itself).

A missing value is the level `(missing)`, the last row. It is not on the
chain of adjacent levels: its step is the difference from the base,
which no monotone bound holds. With that step at zero it is in the
base's group, so a group is then not only a run of adjacent levels;
otherwise it is a group of its own, numbered after the runs.

A declared level with no rows in the fit has `empty = TRUE` and the
coefficient and group of the level it joined (see
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md));
the step that joins it is typed `"empty"`, as the data, not the penalty,
put the two levels together.

## See also

Other fitting:
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md),
[`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md),
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md),
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)

## Examples

``` r
fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20)
act_groups(fit)
#> $driver_age
#>             term level coefficient group       type empty
#> 18-20 driver_age 18-20   0.7431728     1 constraint FALSE
#> 21-23 driver_age 21-23   0.7431728     1       free FALSE
#> 24-26 driver_age 24-26   0.5141135     2 constraint FALSE
#> 27-29 driver_age 27-29   0.5141135     2       free FALSE
#> 30-34 driver_age 30-34   0.0000000     3 constraint FALSE
#> 35-39 driver_age 35-39   0.0000000     3 constraint FALSE
#> 40-44 driver_age 40-44   0.0000000     3       base FALSE
#> 45-49 driver_age 45-49   0.0000000     3 constraint FALSE
#> 50-54 driver_age 50-54  -0.1559175     4       free FALSE
#> 55-59 driver_age 55-59  -0.1676380     5       free FALSE
#> 60-64 driver_age 60-64  -0.2068104     6       free FALSE
#> 65+   driver_age   65+  -0.2068104     6 constraint FALSE
#> 
```
