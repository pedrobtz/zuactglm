# The Tweedie family

A Tweedie exponential dispersion model with fixed power `power` in (1,
2) and log link, as in `statmod::tweedie`. A `power` left `NULL` is
estimated by profile likelihood (stage 5).

## Usage

``` r
act_tweedie(power)
```

## Arguments

- power:

  Tweedie power p in (1, 2).

## Value

A family object in
[`stats::family`](https://rdrr.io/r/stats/family.html) shape.
