# Cross-validation folds by group

Cross-validation folds by group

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
