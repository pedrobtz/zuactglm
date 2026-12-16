# Refit on the selected structure

Fixes the structure of a penalised fit — levels merged by the lasso or
tied by a constraint are collapsed, nominal levels the lasso set to zero
are merged with the base, terms whose coefficients are all zero are
dropped — and refits without penalty, so the published relativities are
unshrunk maximum-likelihood estimates on the chosen grouping (D5).
Standard errors are Wald from the refit's Hessian (Pearson dispersion
for gaussian, gamma and Tweedie).

## Usage

``` r
act_refit(fit, data = NULL)
```

## Arguments

- fit:

  an `act_fit` object with `lambda > 0`.

- data:

  optional data frame; defaults to the fit's training data (the data
  frame, or the batch source, the fit was called with).

## Value

An `act_refit` object: `coefficients`, `se`, `vcov`, the underlying
`fit`, and the `groups` the structure was fixed from.

## Details

The refit's collapsed terms map each raw level to its group, so
[`predict()`](https://rdrr.io/r/stats/predict.html) on the refit's `fit`
scores raw data. For a streamed fit the batch source is called again and
read through the same path as the fit (D6); a source that cannot be read
again, or that no longer gives the fit's kept rows, is refused with
`zuactglm_error_data`.
