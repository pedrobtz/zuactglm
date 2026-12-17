# The Tweedie family

A Tweedie exponential dispersion model with fixed power `power` in (1,
2) and log link, as in `statmod::tweedie`. A `power` left `NULL` is
estimated by profile likelihood over a grid on (1, 2): at each power the
log-likelihood of the fit's kept rows under the Tweedie density, the
compound Poisson-gamma distribution with the fitted means, with the
dispersion \\\phi\\ estimated by Pearson's statistic (a row of prior
weight w has \\\phi / w\\). The fit stores the grid, these
log-likelihoods and the chosen power in `fit$tweedie`; a grid with no
finite log-likelihood is refused with `zuactglm_error_data`.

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

## See also

Other fitting:
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md),
[`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md),
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)

## Examples

``` r
act_tweedie(1.5)
#> 
#> Family: Tweedie 
#> Link function: log 
#> 
fit <- act_fit(claims ~ t_linear(bonus_malus), family = act_tweedie(1.5),
  offset = log(exposure), data = policies)
fit$coefficients
#>  (Intercept)  bonus_malus 
#> -2.521808516  0.009257511 
```
