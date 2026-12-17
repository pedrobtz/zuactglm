# Get started with zuactglm

``` r

library(zuactglm)
```

A pricing actuary bands ages, merges sparse regions and smooths curves
by hand before a GLM gives a usable tariff. zuactglm fits penalised GLMs
that do this banding themselves and return the tariff with the evidence
for each grouping. This page fits a claim-frequency model to `policies`,
a simulated portfolio that ships with the package. Its true bands are
known, so the fit can be checked against them: four driver-age bands,
two regions that differ from the rest, a smooth decline with vehicle age
and a linear bonus-malus effect (see
[`?policies`](https://pedrobtz.github.io/zuactglm/reference/policies.md)).

``` r

head(policies)
#>   policy_id exposure driver_age region vehicle_age bonus_malus claims
#> 1         1     0.76      40-44   west           6          50      0
#> 2         1     0.86      45-49  north          13          50      0
#> 3         1     0.93      35-39  north           0          50      0
#> 4         2     0.68      45-49  north          10         110      0
#> 5         4     0.55      50-54  south           7         110      0
#> 6         4     0.43      18-20   west          16          50      0
```

## Fit a frequency model

[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
takes a formula of terms, a family and the data. Exposure enters as an
offset on the link scale, as in
[`glm()`](https://rdrr.io/r/stats/glm.html). Without a penalty the fit
is the one [`glm()`](https://rdrr.io/r/stats/glm.html) gives.

``` r

fit <- act_fit(
  claims ~ t_nominal(region) + t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies
)
round(fit$coefficients, 3)
#>    (Intercept)   region south    region east    region west region central 
#>         -2.537          0.005          0.303          0.083         -0.279 
#> region islands    bonus_malus 
#>          0.017          0.009
```

## Adjacent levels merge

An ordered factor in
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
is penalised on the differences between neighbouring levels, so a level
whose difference is zero merges with its neighbour. A monotone
constraint keeps the relativities in order.
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md)
shows which levels were merged, and which were held equal by the
constraint.

``` r

fit <- act_fit(
  claims ~ t_fused(driver_age, monotone = "decreasing") +
    t_nominal(region, penalty = "lasso") + t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies,
  lambda = 20
)
act_groups(fit)
#> $driver_age
#>             term level coefficient group       type empty
#> 18-20 driver_age 18-20   0.7513485     1 constraint FALSE
#> 21-23 driver_age 21-23   0.7513485     1       free FALSE
#> 24-26 driver_age 24-26   0.5183270     2 constraint FALSE
#> 27-29 driver_age 27-29   0.5183270     2       free FALSE
#> 30-34 driver_age 30-34   0.0000000     3 constraint FALSE
#> 35-39 driver_age 35-39   0.0000000     3 constraint FALSE
#> 40-44 driver_age 40-44   0.0000000     3       base FALSE
#> 45-49 driver_age 45-49   0.0000000     3 constraint FALSE
#> 50-54 driver_age 50-54  -0.1529693     4       free FALSE
#> 55-59 driver_age 55-59  -0.1669217     5       free FALSE
#> 60-64 driver_age 60-64  -0.2065635     6       free FALSE
#> 65+   driver_age   65+  -0.2065635     6 constraint FALSE
```

## Choose the penalty, publish unshrunk relativities

Cross-validation picks the penalty, with folds by policy so renewals do
not leak between training and validation. The penalty also shrinks what
it keeps, so
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
reports the relativities of a refit without the penalty on the chosen
grouping
([`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)),
with Wald intervals.

``` r

fit <- act_fit(
  claims ~ t_fused(driver_age, monotone = "decreasing") +
    t_nominal(region, penalty = "lasso") + t_spline(vehicle_age) +
    t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies,
  lambda = "cv",
  group = policy_id,
  k = 5,
  nlambda = 10
)
fit$lambda
#> [1] 14.53412
act_relativities(fit, "driver_age")[, c("level", "relativity", "lower", "upper", "group")]
#>    level relativity     lower     upper group
#> 1  18-20  2.1617300 1.8568845 2.5166222     1
#> 2  21-23  2.1617300 1.8568845 2.5166222     1
#> 3  24-26  1.6973559 1.4822181 1.9437200     2
#> 4  27-29  1.6973559 1.4822181 1.9437200     2
#> 5  30-34  1.0000000        NA        NA     3
#> 6  35-39  1.0000000        NA        NA     3
#> 7  40-44  1.0000000        NA        NA     3
#> 8  45-49  1.0000000        NA        NA     3
#> 9  50-54  0.8453841 0.7307351 0.9780209     4
#> 10 55-59  0.8453841 0.7307351 0.9780209     4
#> 11 60-64  0.7835977 0.6722134 0.9134381     5
#> 12   65+  0.7835977 0.6722134 0.9134381     5
```

The true relativities against the `40-44` band are 2.0, 1.5, 1.0 and
0.7. The fit keeps every true step, and may split a band the data cannot
yet tell apart. Two levels in one group share one relativity.

``` r

act_relativities(fit, "region")[, c("level", "relativity", "merged_with_base")]
#>     level relativity merged_with_base
#> 1   north  1.0000000            FALSE
#> 2   south  1.0000000             TRUE
#> 3    east  1.3549255            FALSE
#> 4    west  1.0685213            FALSE
#> 5 central  0.7450297            FALSE
#> 6 islands  1.0000000             TRUE
```

## Export the tariff

A rating engine prices a policy as the base rate times one relativity
per factor.
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
exports exactly that, so it takes a model of factor terms only: a spline
or a linear term has no table. Here the factor terms are fitted alone,
at the penalty cross-validation chose.

``` r

tariff_fit <- act_fit(
  claims ~ t_fused(driver_age, monotone = "decreasing") +
    t_nominal(region, penalty = "lasso"),
  family = poisson(),
  offset = log(exposure),
  data = policies,
  lambda = fit$lambda
)
out <- act_tariff(tariff_fit, file.path(tempdir(), "tariff"))
basename(out$files)
#> [1] "tariff_1_driver_age.csv" "tariff_2_region.csv"    
#> [3] "base_rate.csv"           "tariff.json"
```

There is one CSV table per term, named by the term’s position and
variable, and the base rate. `tariff.json` maps each term to its table
and also records the formula, penalty, data size and a hash of the
coefficients, for the reviewer.

## Where next

Every function is listed in the
[reference](https://pedrobtz.github.io/zuactglm/reference/index.html).
