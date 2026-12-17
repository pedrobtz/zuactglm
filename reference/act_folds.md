# Cross-validation folds by group

The fold of a key is FNV-1a-64 of its text's UTF-8 bytes, the hash's
high and low 32 bits combined by exclusive or, modulo `k`, plus 1: a
pure function of the key, the same in every session and on every
platform. A number's text is its 17 significant digits
(`sprintf("%.17g")`), so an integer and a double of the same value share
a fold, and `-0` is `0`; a factor's is its label, and other keys are
taken by [`as.character()`](https://rdrr.io/r/base/character.html), in
any encoding.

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

Integer fold ids in `1..k`; a pure function of the key.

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
