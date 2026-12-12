# Get started with zuactglm

``` r

library(zuactglm)
```

A pricing actuary bands ages, merges sparse regions and smooths curves
by hand before a GLM gives a usable tariff. zuactglm fits penalised GLMs
that do this banding themselves and return the tariff with the evidence
for each grouping. This page fits a claim-frequency model to one small
simulated portfolio:

``` r

set.seed(1)
n <- 5000
bands <- c("18-24", "25-29", "30-39", "40-49", "50-64", "65+")
policies <- data.frame(
  policy_id = sample(2000, n, replace = TRUE),
  exposure = runif(n, 0.1, 1),
  driver_age_band = factor(sample(bands, n, TRUE), bands, ordered = TRUE),
  region = factor(sample(c("north", "south", "east", "west"), n, TRUE)),
  bonus_malus = sample(50:150, n, TRUE)
)
policies$claims <- rpois(n, 0.1 * policies$exposure)
```

## Fit a frequency model

[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md)
takes a formula of terms, a family and the data. Exposure enters as an
offset on the link scale, as in
[`glm()`](https://rdrr.io/r/stats/glm.html).

``` r

fit <- act_fit(
  claims ~ t_nominal(region) + t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies
)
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
  claims ~ t_fused(driver_age_band, monotone = "decreasing") +
           t_nominal(region) + t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies
)
act_groups(fit)
```

## Choose the penalty, publish unshrunk relativities

Cross-validation picks the penalty, with folds by policy so renewals do
not leak between training and validation. The penalty also shrinks what
it keeps, so
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
refits without it on the chosen grouping.

``` r

fit <- act_fit(
  claims ~ t_fused(driver_age_band, monotone = "decreasing") +
           t_nominal(region) + t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies,
  lambda = "cv",
  folds = act_folds(policies$policy_id, k = 5)
)
refit <- act_refit(fit)
act_relativities(refit, "driver_age_band")
```

## Export the tariff

[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
writes one table per term and the base rate. The JSON form also records
the formula, penalty, data size and a hash of the coefficients, for the
reviewer.

``` r

act_tariff(refit, "tariff.json")
```

## Where next

Every function is listed in the
[reference](https://pedrobtz.github.io/zuactglm/reference/index.html).
