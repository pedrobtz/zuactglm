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

  optional data frame; defaults to the fit's training data.

## Value

An `act_refit` object: `coefficients`, `se`, `vcov`, the underlying
`fit`, and the `groups` the structure was fixed from.
