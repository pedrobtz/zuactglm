# zuactglm: Penalised Generalised Linear Models for Insurance Pricing

Fits penalised generalised linear models for insurance pricing: Poisson
claim frequency, gamma severity and Tweedie pure premium, as well as
binomial and Gaussian responses, with offsets and weights, in memory or
streamed in batches. Penalties fuse adjacent levels of ordered factors
(Tibshirani et al. (2005)
[doi:10.1111/j.1467-9868.2005.00490.x](https://doi.org/10.1111/j.1467-9868.2005.00490.x)
), merge nominal levels with their base, smooth spline rating curves
(Eilers and Marx (1996)
[doi:10.1214/ss/1038425655](https://doi.org/10.1214/ss/1038425655) ),
keep relativities monotone and drop terms, as in Devriendt et al. (2021)
[doi:10.1016/j.insmatheco.2020.11.010](https://doi.org/10.1016/j.insmatheco.2020.11.010)
. One bounded coordinate descent solver (Friedman et al. (2010)
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01) )
fits them all, and the Tweedie power can be chosen by profile likelihood
(Dunn and Smyth (2005)
[doi:10.1007/s11222-005-4070-y](https://doi.org/10.1007/s11222-005-4070-y)
). The penalty is chosen by grouped cross-validation, and an unpenalised
refit on the chosen grouping gives the published relativities with Wald
intervals. The result is a tariff: relativities, merged-level maps, lift
and Gini statistics, and an export of the tables.

## Errors

Catch `zuactglm_error` to handle any package error. Its subclasses are
`zuactglm_error_data` for invalid data, `zuactglm_error_size` for size
limits, and `zuactglm_error_converge` for failed convergence.

## See also

Useful links:

- <https://github.com/pedrobtz/zuactglm>

- <https://pedrobtz.github.io/zuactglm/>

- Report bugs at <https://github.com/pedrobtz/zuactglm/issues>

## Author

**Maintainer**: Pedro Baltazar <pedrobtz@gmail.com> \[copyright holder\]

Authors:

- Pedro Baltazar <pedrobtz@gmail.com> \[copyright holder\]
