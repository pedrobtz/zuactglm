# The penalty path of a fit

The penalty path of a fit

## Usage

``` r
act_path(fit)
```

## Arguments

- fit:

  an `act_fit` object fitted with `lambda = "path"` or `"cv"`.

## Value

A list with `lambda`, `deviance` (the model's deviance at each
\\\lambda\\, as [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
reports it), `objective` (the penalised objective the fit minimises, the
deviance plus twice the penalty) and the coefficient matrix (rows =
coefficients, columns = \\\lambda\\), class `act_path`.

## See also

Other fitting:
[`act_fit()`](https://pedrobtz.github.io/zuactglm/reference/act_fit.md),
[`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md),
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)

## Examples

``` r
fit <- act_fit(claims ~ t_nominal(region, penalty = "lasso"),
  family = poisson(), offset = log(exposure), data = policies,
  lambda = "path", nlambda = 10)
path <- act_path(fit)
path$lambda
#>  [1] 213.352429 127.901421  76.674888  45.965387  27.555526  16.519104
#>  [7]   9.902943   5.936658   3.558933   2.133524
path$deviance
#>  [1] 8143.458 8122.076 8111.278 8107.300 8105.208 8104.355 8104.049 8103.938
#>  [9] 8103.898 8103.879
```
