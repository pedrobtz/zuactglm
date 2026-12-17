
<!-- README.md is generated from README.Rmd. Please edit that file -->

# zuactglm

<!-- badges: start -->

[![R-CMD-check](https://github.com/pedrobtz/zuactglm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/pedrobtz/zuactglm/actions/workflows/R-CMD-check.yaml)
[![coverage](https://raw.githubusercontent.com/pedrobtz/zuactglm/gh-pages/badges/coverage.svg)](https://github.com/pedrobtz/zuactglm/actions/workflows/coverage.yaml)
<!-- badges: end -->

zuactglm fits the generalised linear models that set insurance premiums:
claim frequency, severity and pure premium, with exposure as an offset.
Its penalties do the banding an actuary otherwise does by hand.

- **Fused levels.** Adjacent levels of an ordered factor merge when the
  data cannot tell them apart, optionally keeping the relativities in
  order.
- **Smooth curves and dropped terms.** Splines for numeric variables;
  levels and whole terms the lasso sets to zero.
- **Evidence for each grouping.** The penalty is chosen by
  cross-validation with folds by policy, and the published relativities
  come from an unpenalised refit on the chosen grouping.
- **A tariff.** Relativities with intervals, lift and Gini, a comparison
  of two model versions, and an export a rating engine can price from.

It depends on base R only.

## Installation

Install zuactglm from [r-universe](https://pedrobtz.r-universe.dev):

``` r
install.packages(
  "zuactglm",
  repos = c("https://pedrobtz.r-universe.dev", "https://cloud.r-project.org")
)
```

or the development version from
[GitHub](https://github.com/pedrobtz/zuactglm):

``` r
# install.packages("pak")
pak::pak("pedrobtz/zuactglm")
```

zuarrow, which lets `act_fit()` read Arrow record batches, is optional
and is on [r-universe](https://pedrobtz.r-universe.dev):

``` r
install.packages("zuarrow", repos = "https://pedrobtz.r-universe.dev")
```

## Example

`policies` is a simulated portfolio that ships with the package, with
known bands. A fused term merges the twelve driver-age levels into
bands:

``` r
library(zuactglm)
fit <- act_fit(
  claims ~ t_fused(driver_age, monotone = "decreasing") + t_linear(bonus_malus),
  family = poisson(),
  offset = log(exposure),
  data = policies,
  lambda = 20
)
rel <- act_relativities(fit, "driver_age")
rel[, c("level", "relativity", "group")]
#>    level relativity group
#> 1  18-20  2.1587536     1
#> 2  21-23  2.1587536     1
#> 3  24-26  1.6830739     2
#> 4  27-29  1.6830739     2
#> 5  30-34  1.0000000     3
#> 6  35-39  1.0000000     3
#> 7  40-44  1.0000000     3
#> 8  45-49  1.0000000     3
#> 9  50-54  0.8505231     4
#> 10 55-59  0.8335397     5
#> 11 60-64  0.7810897     6
#> 12   65+  0.7810897     6
```

The [Get
started](https://pedrobtz.github.io/zuactglm/articles/zuactglm.html)
article goes on to cross-validation and the tariff export.

## Case study: French motor claims

freMTPL2 holds 677 991 French motor third-party liability policies with
their claims, from the CASdatasets collection by Dutang and Charpentier
([doi:10.57745/P0KHAG](https://doi.org/10.57745/P0KHAG)). It is
downloaded at a pinned commit and checked against its md5 sums; it is
not part of the package.
[tools/fremtpl2-data.R](https://github.com/pedrobtz/zuactglm/blob/main/tools/fremtpl2-data.R)
holds the download and the column preparation: exposure capped at one
year, driver age split at 30, vehicle age capped at 20 years, and the
hand bands of a traditional model. A fifth of the policies is held out,
drawn by a key of its own so that it is not one of the cross-validation
folds below, which would then have no rows.

``` r
source("tools/fremtpl2-data.R")
raw <- fremtpl2_load()
d <- fremtpl2_prepare(raw$freq)
dim(d)
#> [1] 677991     19
holdout <- act_folds(paste("holdout", d$IDpol), k = 5) == 1
train <- d[!holdout, ]
test <- d[holdout, ]
```

### Frequency

Driver age is free below 30 and monotone increasing above it, vehicle
age is a spline, regions and brands are nominal with a lasso,
bonus-malus and log density are linear, and area and vehicle power are
fused. Five-fold cross-validation by policy picks the penalty.

``` r
fremtpl2_formula
#> ClaimNb ~ t_fused(AgeYoung, base = "30") + t_fused(AgeOld, base = "30", 
#>     monotone = "increasing") + t_spline(VehAge) + t_linear(BonusMalus) + 
#>     t_nominal(Region, penalty = "lasso") + t_fused(Area) + t_fused(Power) + 
#>     t_nominal(VehBrand, penalty = "lasso") + t_nominal(VehGas) + 
#>     t_linear(LogDensity)
freq <- act_fit(fremtpl2_formula, family = poisson(), offset = log(Exposure),
                data = train, lambda = "cv", group = IDpol, k = 5, nlambda = 30,
                lambda.min.ratio = 1e-3)
freq$lambda
#> [1] 34.59886
```

The fit chose these bands, with no manual banding:

``` r
bands <- function(g) {
  runs <- split(g$level, g$group)
  paste(vapply(runs, function(l) if (length(l) == 1) l[1] else
    paste0(l[1], "-", l[length(l)]), ""), collapse = " | ")
}
groups <- act_groups(freq)
names(groups) <- vapply(groups, function(g) g$term[1], "")
vapply(groups, bands, "")
#>                                                                                    AgeYoung 
#>                                  "18 | 19 | 20 | 21 | 22-23 | 24 | 25 | 26 | 27-28 | 29-30" 
#>                                                                                      AgeOld 
#> "30-31 | 32 | 33-34 | 35-36 | 37 | 38-39 | 40 | 41-42 | 43 | 44-77 | 78-85 | 86-88 | 89-90" 
#>                                                                                        Area 
#>                                                                         "A | B-C | D-E | F" 
#>                                                                                       Power 
#>                                                        "4 | 5 | 6-7 | 8 | 9 | 10 | 11 | 12"
```

Their relativities come from the unpenalised refit, with Wald intervals:

``` r
area <- act_relativities(freq, "Area")
area[, c("level", "relativity", "lower", "upper", "group")]
#>   level relativity     lower    upper group
#> 1     A  0.9465301 0.8934119 1.002807     1
#> 2     B  1.0000000        NA       NA     2
#> 3     C  1.0000000        NA       NA     2
#> 4     D  1.0984417 1.0383164 1.162049     3
#> 5     E  1.0984417 1.0383164 1.162049     3
#> 6     F  1.0623843 0.9331904 1.209464     4
```

### Severity

The claim amounts are joined to the policies. A gamma model of the
average claim amount, weighted by the number of claims, has fewer terms,
as fewer than 30 000 policies have a claim.

``` r
amount <- tapply(raw$sev$ClaimAmount, as.character(raw$sev$IDpol), sum)
claimed <- train[train$ClaimNb > 0, ]
claimed$Severity <- unname(amount[as.character(claimed$IDpol)]) / claimed$ClaimNb
sev <- act_fit(Severity ~ t_spline(DrivAge) + t_fused(Area) +
                 t_nominal(VehGas) + t_linear(BonusMalus),
               family = Gamma(link = "log"), weights = ClaimNb,
               data = claimed, lambda = "cv", group = IDpol, k = 5, nlambda = 20)
vapply(act_groups(sev), bands, "")
#> [1] "A-F"
```

Cross-validation merges every area level for severity: where a car is
driven changes how often it claims, not the average claim.

### Pure premium

The pure premium per policy-year is the product of the two refits’
predictions.

``` r
premium <- predict(act_refit(freq)$fit, test, type = "response") *
  predict(act_refit(sev)$fit, test, type = "response")
summary(premium)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   29.76   99.17  127.04  182.47  174.98 8735.26
```

### Against hand bands

The traditional model bands driver age, vehicle age and power by hand
and fits without a penalty, as `glm()` does. `act_compare()` scores both
on the holdout.

``` r
hand <- act_fit(fremtpl2_hand_formula, family = poisson(), offset = log(Exposure),
                data = train)
cmp <- act_compare(hand, freq, test)
cmp$gini
#>       old       new 
#> 0.2829179 0.2868993
c(hand = length(hand$coefficients),
  fused = length(act_refit(freq)$coefficients))
#>  hand fused 
#>    54    67
```

On the holdout the fused model ranks the risks a little better, with a
Gini of 0.287 against 0.283. It spends more coefficients, 67 against 54,
because cross-validation kept fine steps in driver age and vehicle
power. Its age curve follows the data instead of fixed band edges:

``` r
ages <- 18:90
young <- act_relativities(freq, "AgeYoung")
old <- act_relativities(freq, "AgeOld")
fused_curve <- young$relativity[match(pmin(ages, 30), young$level)] *
  old$relativity[match(pmax(ages, 30), old$level)]
hand_rel <- act_relativities(hand, "AgeBand")
band <- cut(ages, c(17, 20, 25, 30, 40, 50, 60, 70, Inf), labels = hand_rel$level)
hand_curve <- hand_rel$relativity[match(band, hand_rel$level)] /
  hand_rel$relativity[hand_rel$level == "26-30"]
plot(ages, fused_curve, type = "s", lwd = 2, ylim = range(fused_curve, hand_curve),
     xlab = "Driver age", ylab = "Relativity to age 30")
lines(ages, hand_curve, type = "s", lty = 2)
legend("bottomright", c("fused, chosen by cross-validation", "hand bands"),
       lwd = c(2, 1), lty = c(1, 2), bty = "n")
```

<img src="man/figures/README-age-curve-1.png" alt="Driver-age relativity to age 30, from 18 to 90, for the fused model chosen by cross-validation (solid line) and the hand-banded model (dashed line)." width="100%" />

The fits behind this case study are checked in CI: the frequency fit
meets its optimality conditions and its refit equals `glm()` on the
selected grouping
([tools/compare/fremtpl2.R](https://github.com/pedrobtz/zuactglm/blob/main/tools/compare/fremtpl2.R)).
