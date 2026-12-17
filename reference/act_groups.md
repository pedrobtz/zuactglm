# Level groups of a fit

For each
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
term, the adjacent level merges: a \\\delta\\ set to zero by the lasso
is a `"lasso"` merge, a step held at zero by a monotone bound is a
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

A list with one data frame per fused or monotone-spline term. A fused
term's has `term`, `level`, `coefficient`, `group`, `type` and `empty`.
A monotone spline's has `term`, `index`, `coefficient`, `first_diff`
(the step from the previous B-spline coefficient, the first from the
dropped first coefficient, 0) and `type` (`"constraint"` where the bound
holds the step at zero, else `"free"`).

## Details

Fused rows are in level order. `group` numbers the runs of adjacent
levels with equal coefficients; `type` says how a level relates to its
neighbour toward the base (`"base"` for the base itself).

A missing value is the level `(missing)`, the last row. It is not on the
chain of adjacent levels (D28): its step is the difference from the
base, which no monotone bound holds. With that step at zero it is in the
base's group, so a group is then not only a run of adjacent levels;
otherwise it is a group of its own, numbered after the runs.

A declared level with no rows in the fit has `empty = TRUE` and the
coefficient and group of the level it joined (see
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md));
the step that joins it is typed `"empty"`, as the data, not the penalty,
put the two levels together.
