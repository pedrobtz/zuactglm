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

## Examples

``` r
act_folds(c("A1", "B2", "C3", "A1"), k = 2)
#> [1] 1 1 1 1
folds <- act_folds(policies$policy_id, k = 5)
table(folds)
#> folds
#>    1    2    3    4    5 
#> 3991 4005 4008 4041 3955 
```
