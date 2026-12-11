# The Tweedie family

A Tweedie exponential dispersion model with fixed power `power` in (1,
2) and log link, as in `statmod::tweedie`. A `power` left `NULL` is
estimated by profile likelihood over a grid on (1, 2) (D9).

## Usage

``` r
act_tweedie(power = NULL)
```

## Arguments

- power:

  Tweedie power p in (1, 2), or `NULL` to estimate it.

## Value

A family object in
[`stats::family`](https://rdrr.io/r/stats/family.html) shape.
