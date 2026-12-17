# Refit on the selected structure

Fixes the structure of a penalised fit — levels merged by the lasso or
tied by a constraint are collapsed, nominal levels the lasso set to zero
are merged with the base, terms whose coefficients are all zero are
dropped, and a numeric term whose own coefficients are zero but whose
missing-value indicator (`na = "level"`) is not keeps the indicator
alone — and refits without penalty, so the published relativities are
unshrunk maximum-likelihood estimates on the chosen grouping.

## Usage

``` r
act_refit(fit, data = NULL)
```

## Arguments

- fit:

  an `act_fit` object with `lambda > 0`.

- data:

  optional data frame; defaults to the fit's training data (the data
  frame, or the batch source, the fit was called with). The fit's offset
  and weights are evaluated in it and must give one number per row, as
  in
  [`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md).

## Value

An `act_refit` object: `coefficients`, `se`, `vcov` (named by the
coefficients), the `dispersion`, `at_bound` (one flag per coefficient),
the underlying `fit`, and the `groups` the structure was fixed from.

## Details

Standard errors are Wald, from the refit's Hessian, as
[`stats::summary.glm()`](https://rdrr.io/r/stats/summary.glm.html) gives
them: the dispersion is 1 for
[`poisson()`](https://rdrr.io/r/stats/family.html) and
[`binomial()`](https://rdrr.io/r/stats/family.html), and Pearson's
statistic over n - k degrees of freedom for every other family (the
quasi families, gaussian, gamma, inverse Gaussian and Tweedie). A
monotone
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
keeps its bound in the refit, and so does a monotone
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
term, refitted as a fused term on its groups in level order, so its
published relativities keep the declared order; a step the bound holds
at zero, or a signed
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md)
coefficient held at its bound, is a constraint that binds, part of the
selected structure. It is held fixed in the covariance and not counted
in k, so the standard errors are those of
[`glm()`](https://rdrr.io/r/stats/glm.html) with the tied basis columns
merged, and `at_bound` flags the coefficient.

The refit runs under the fit's own limits: its `max_coef`, iteration
limits and tolerances, thread count and batch size.

The refit's collapsed terms map each raw level to its group, so
[`predict()`](https://rdrr.io/r/stats/predict.html) on the refit's `fit`
scores raw data. For a streamed fit the batch source is called again and
read through the same path as the fit; a source that cannot be read
again, or that no longer gives the fit's kept rows, is refused with
`zuactglm_error_data`. The fit keeps a fingerprint (a 64-bit hash) of
its kept rows' encoded terms, response, weights and offset, and the
training data re-read must match it: data that kept its row count but
changed a value the model reads, or a stream that yields the same rows
in another order, is refused too. Columns the model does not read may
change.

## See also

Other fitting:
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md),
[`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md),
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md),
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)

## Examples

``` r
fit <- act_fit(claims ~ t_fused(driver_age, monotone = "decreasing"),
  family = poisson(), offset = log(exposure), data = policies, lambda = 20)
refit <- act_refit(fit)
cbind(estimate = refit$coefficients, se = refit$se)
#>                estimate         se
#> (Intercept)  -1.9690689 0.03801430
#> driver_age 1  0.7693242 0.07753255
#> driver_age 2  0.5199328 0.06912612
#> driver_age 4 -0.1624379 0.09408769
#> driver_age 5 -0.1751065 0.10264500
#> driver_age 6 -0.2453487 0.07821754
```
