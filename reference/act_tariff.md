# Export a tariff

Writes one CSV table per factor term of the fit, a `base_rate.csv`, and
one JSON file, `tariff.json`. A rating engine can reprice from the
tables alone: rate = base rate x product of the term relativities.

## Usage

``` r
act_tariff(fit, path)
```

## Arguments

- fit:

  an
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
  object.

- path:

  directory to write the tariff to: one that does not exist (it is
  created, with its parents), an empty one, or a previous tariff, which
  is replaced whole. A directory holding anything else (a file that is
  not one of a tariff's: a `tariff.json` that zuactglm wrote, a
  `base_rate.csv` and tables named by the rule above) is refused with
  `zuactglm_error_data` and left as it is.

## Value

Invisibly, a list: `files`, the paths written, and `document`, the R
list that `tariff.json` serialises.

## Details

Each table is what
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
returns: variable, level, merged group, relativity, s.e. and refit
interval. It has a row for every level of the factor; an empty one is
priced as the level it joined (see
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md))
and flagged in its `empty` column, also for the `fit` of an
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
whose collapsed terms keep a row per raw level. The tables and the base
rate come from the unpenalised refit on the selected structure, one
refit for every table, so a streamed fit's source is read once more.

The table of term k of the formula is `tariff_<k>_<label>.csv`, its
label the term's expression with every byte outside `A-Za-z0-9_.-`
replaced by `_` and cut to 32 bytes, so the names are distinct on a
case-insensitive filesystem and valid on every one:
`t_nominal(relevel(region, "west"))` as the fourth term writes
`tariff_4_relevel_region___west__.csv`.

`tariff.json` maps each term to its file in `files` and states the rule
in `file_naming`. It also records the package version, family, its
`link`, the Tweedie variance `power` (`null` for other families) and,
when
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md)
chose it, the profile it was chosen by (`tweedie`: `power`, `grid`,
`loglik`, else `null`), formula, \\\lambda\\, whether the penalty was
scaled (`scale`, see
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)),
the kept training rows' count and total exposure (the sum of
`exp(offset)` over them, so the row count when there is no offset), the
base rate, the exported coefficients and a hash of the coefficient
vector, and per term the levels that had no rows in the fit
(`empty_levels`). `tables` and `empty_levels` are JSON objects keyed by
variable, [`{}`](https://rdrr.io/r/base/Paren.html) for a tariff with no
factor term left, and `files` an array.

The tables price a fit with a log link and factor terms only: a fit with
another link, or with a surviving
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
or
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md)
term, is refused, and so is one whose numeric term has a missing-value
indicator (`na = "level"`), even when the term's own coefficients are
zero.

Files are UTF-8 whatever the session's locale; a level name with a
control character is refused, as no CSV reader keeps it intact. Numbers
are written with 17 significant digits, which any correctly rounded
reader turns back into the same doubles; R's own
[`utils::read.csv()`](https://rdrr.io/r/utils/read.table.html) does so
only on builds whose long double has a 64-bit mantissa, and can be one
unit in the last place off elsewhere (arm64 macOS, builds without long
double).

The files are written into a new directory beside `path` and renamed
into place, so `path` never holds a partial export or a mix of two: a
write that fails is `zuactglm_error_data` and leaves `path` as it was. A
previous tariff at `path` is moved aside, then removed once the new one
is in place, so for that moment `path` does not exist.

## See also

Other pricing:
[`act_compare()`](https://pedrobtz.github.io/zuactglm/reference/act_compare.md),
[`act_gini()`](https://pedrobtz.github.io/zuactglm/reference/act_gini.md),
[`act_lift()`](https://pedrobtz.github.io/zuactglm/reference/act_lift.md),
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)

## Examples

``` r
fit <- act_fit(
  claims ~ t_fused(driver_age, monotone = "decreasing") +
    t_nominal(region, penalty = "lasso"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20
)
out <- act_tariff(fit, file.path(tempdir(), "tariff"))
basename(out$files)
#> [1] "tariff_1_driver_age.csv" "tariff_2_region.csv"    
#> [3] "base_rate.csv"           "tariff.json"            
read.csv(out$files[2])
#>   variable   level relativity         se     lower     upper group  base
#> 1   region   north  1.0000000 0.00000000        NA        NA     1  TRUE
#> 2   region   south  1.0000000 0.00000000        NA        NA     1 FALSE
#> 3   region    east  1.3555800 0.08721339 1.1949831 1.5377600     2 FALSE
#> 4   region    west  1.0747483 0.07514235 0.9371173 1.2325926     3 FALSE
#> 5   region central  0.7466484 0.06606791 0.6277645 0.8880462     4 FALSE
#> 6   region islands  1.0000000 0.00000000        NA        NA     1 FALSE
#>   merged_with_base empty
#> 1            FALSE FALSE
#> 2             TRUE FALSE
#> 3            FALSE FALSE
#> 4            FALSE FALSE
#> 5            FALSE FALSE
#> 6             TRUE FALSE
```
