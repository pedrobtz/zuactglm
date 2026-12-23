# Cross-validation folds by group

The fold of a key is FNV-1a-64 of its text's UTF-8 bytes, the hash's
high and low 32 bits combined by exclusive or, modulo `k`, plus 1: a
pure function of the key, the same in every session and on every
platform. A number's text is its 17 significant digits, as C's
`printf("%.17g")` writes them (R's own
[`sprintf()`](https://rdrr.io/r/base/sprintf.html) gets the last digits
wrong on Windows arm64), so an integer and a double of the same value
share a fold, and `-0` is `0`; a factor's is its label, and other keys
are taken by [`as.character()`](https://rdrr.io/r/base/character.html),
in any encoding.

## Usage

``` r
act_folds(group, k = 10L)
```

## Arguments

- group:

  a vector of group keys, one per row.

- k:

  number of folds (\>= 2).

## Value

Integer fold ids from 1 to `k`; a pure function of the key.

## See also

Other fitting:
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md),
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md),
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md),
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)

## Examples

``` r
act_folds(c("A1", "B2", "C3", "A1"), k = 2)
#> [1] 1 1 1 1
folds <- act_folds(policies$policy_id, k = 5)
table(folds)
#> folds
#>    1    2    3    4    5 
#> 4046 3951 3898 4044 4061 
```
