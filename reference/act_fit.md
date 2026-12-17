# Fit a penalised generalised linear model

Fits a generalised linear model over terms built from
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md),
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md),
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md),
[`t_fixed()`](https://pedrobtz.github.io/zuactglm/reference/t_fixed.md),
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
and
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md),
penalised by a lasso, a ridge or neither per term, by iteratively
reweighted least squares (IRLS). Each outer step passes over the rows
once to build the quadratic approximation of the deviance at the current
coefficients; the inner step minimises that quadratic plus the penalties
by coordinate descent, each coefficient held within its bounds (the
monotone and sign constraints), with no pass over the data; a line
search on the penalised deviance then takes the step. Fused levels and
spline smoothness are penalties on reparametrised coefficients, so every
term is solved by that one engine. With `lambda = 0` and no binding
bound the fit is the one
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) gives for the
corresponding stats family.

## Usage

``` r
act_fit(
  formula,
  family = stats::gaussian(),
  data,
  offset = NULL,
  weights = NULL,
  max_coef = 4000,
  lambda = 0,
  maxit = 100,
  tol = 1e-12,
  inner_maxit = 100000L,
  inner_tol = 1e-12,
  nlambda = 100L,
  lambda.min.ratio = 0.01,
  group = NULL,
  k = 10L,
  rule = c("min", "1se"),
  start = NULL,
  threads = NULL,
  scale = TRUE
)
```

## Arguments

- formula:

  terms of `t_*()` constructors, e.g. `y ~ t_linear(x) + t_nominal(f)`.
  The terms, their arguments and the response are evaluated in `data`,
  then in the formula's environment, as
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) evaluates them;
  `offset`, `weights` and `group` in `data`, then in the caller's frame.
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md)
  use the same environments.

- family:

  a stats family ([`poisson()`](https://rdrr.io/r/stats/family.html),
  [`gaussian()`](https://rdrr.io/r/stats/family.html),
  [`binomial()`](https://rdrr.io/r/stats/family.html),
  [`Gamma()`](https://rdrr.io/r/stats/family.html)) or
  [`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md).
  A Tweedie power of `NULL` is chosen by profile likelihood over a grid
  on (1, 2).

- data:

  data frame the terms and offset are evaluated in (a matrix is refused:
  convert it with
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)), or a
  function returning a data frame or a list of batches (data frames, or
  arrow record batches when zuarrow is installed), called once per read.
  It is not a generator called until it is exhausted: a function that
  returns a bare data frame is called a second time, and refused with
  `zuactglm_error_data` unless that second result is
  [`identical()`](https://rdrr.io/r/base/identical.html) to the first,
  so a source that yields one chunk per call is refused rather than
  fitted on its first chunk.
  [`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
  [`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
  and
  [`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
  call the function again, so it must yield the same rows each time. A
  factor column may carry only the levels its batch holds: the fit takes
  the level order consistent with every batch's. For an ordered factor
  that order must be fixed by the batches, or the fit is refused with
  `zuactglm_error_data`, so a batch should declare every level when no
  other batch orders them. Batches must have the same columns; a batch
  with others, or a source that fails, is refused with
  `zuactglm_error_data`.

- offset:

  offset on the link scale, e.g. `log(exposure)`.

- weights:

  prior weights, finite and non-negative: a negative or non-finite
  weight is refused with `zuactglm_error_data`, as
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) refuses it. Rows
  with zero weight or a non-finite offset are dropped and counted in the
  fit. For a binomial response `cbind(successes, failures)` the trials
  multiply the prior weights, as in
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html), so a row with no
  trials is dropped too.

- max_coef:

  maximum number of coefficients, a whole number \>= 1, counted after
  empty levels are removed; a larger model is refused with
  `zuactglm_error_size` once its terms' columns are counted, before any
  spline basis, Hessian or workspace of that size is allocated. The
  error names the three terms with the most coefficients, and its
  condition carries `coefficients`, `max_coef` and `terms`, every term's
  count, largest first.

- lambda:

  penalty level, one finite number \>= 0; 0 (default) is the unpenalised
  fit, `"path"` fits the whole \\\lambda\\ path, `"cv"` selects
  \\\lambda\\ by grouped cross-validation (needs `group`). The path
  starts at \\\lambda\_{max}\\, the smallest \\\lambda\\ at which every
  lasso coefficient is zero: the largest gradient over the lasso
  coordinates, each divided by its multiplier (see `scale`), at the fit
  with those coordinates at zero and every other term fitted, an
  unpenalised term (or one of weight 0) freely, as `glmnet` fits its
  `penalty.factor = 0` columns, and a ridge term (a
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
  by default) under its ridge at \\\lambda\_{max}\\ itself, which a
  short search finds. A search that does not end is
  `zuactglm_error_converge`. A ridge never sets a coefficient to zero,
  so a model without a lasso term of positive weight (ridge terms only,
  a
  [`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
  included) has no \\\lambda\_{max}\\: its `"path"` or `"cv"` is refused
  with `zuactglm_error_data`, and it is fitted at a numeric `lambda`.

- maxit:

  maximum IRLS iterations, a whole number \>= 1; non-convergence is
  `zuactglm_error_converge`.

- tol:

  convergence tolerance, a number \> 0. IRLS has converged when the
  penalised deviance changes by less than `tol` relative, as
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html) tests its `epsilon`.
  Under a non-canonical link (Gamma, inverse Gaussian or
  [`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md)
  with the log link, for example), where IRLS converges linearly, the
  step must also move no coefficient by more than
  `1e-4 * sqrt(tol) + inner_tol` times the sum of its size and the
  smaller of 1 and the coefficient that moves the linear predictor by
  one (in IRLS-weighted root mean square): the deviance test alone stops
  such a fit about 1e-7 from the optimum. Under a canonical link IRLS is
  Newton's method and the deviance test is enough. The default puts
  unpenalised coefficients within 1e-8 relative of the
  maximum-likelihood ones for every family, closer than
  [`glm()`](https://rdrr.io/r/stats/glm.html) at its own default
  `epsilon = 1e-8`.

- inner_maxit:

  maximum coordinate-descent sweeps per inner step, a whole number \>=
  1; a step that has not met `inner_tol` by then is
  `zuactglm_error_converge`. The limit guards against a stalled solve
  rather than setting the precision: correlated fused steps and spline
  columns need thousands of sweeps, each costing O(K^2) for K
  coefficients.

- inner_tol:

  coordinate-descent step tolerance, a number \> 0, relative: an inner
  step has converged when no coefficient moves in a sweep by more than
  `inner_tol` times the sum of its size and the smaller of 1 and the
  coefficient that moves the linear predictor by one, measured against
  the intercept (\\\sqrt{H\_{11} / H\_{jj}}\\ in the inner system's
  curvature). A coefficient of a covariate on a wide or narrow scale is
  so held to the same precision whatever its units, and the intercept,
  factor levels, fused steps and spline columns to `inner_tol` times
  their size plus 1.

- nlambda:

  number of \\\lambda\\ values on the path, a whole number \>= 1.

- lambda.min.ratio:

  smallest \\\lambda\\ as a fraction of \\\lambda\_{max}\\ on the path,
  in (0, 1).

- group:

  group key for `lambda = "cv"`; all rows of a group land in one fold
  ([`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md)).

- k:

  number of folds for `lambda = "cv"`, a whole number \>= 2. Every fold
  must hold kept rows: a group key with too few groups for `k` folds,
  which leaves a fold empty, is refused with `zuactglm_error_data`.

- rule:

  `"min"` (default) picks the \\\lambda\\ with minimum out-of-fold
  deviance, `"1se"` the largest within one standard error.

- start:

  optional starting coefficient vector (warm start), finite, one value
  per coefficient.

- threads:

  OpenMP worker threads for the C accumulation; defaults to the option
  `zuactglm.threads`, else the OpenMP maximum capped by
  `OMP_THREAD_LIMIT`, `_R_CHECK_LIMIT_CORES_` and forked children.
  Results are bit-identical at any thread count.

- scale:

  `TRUE` (default) or `FALSE`; anything else is refused with
  `zuactglm_error_data`. With `TRUE` a penalty acts on the standardised
  coefficient \\u \beta\\, so that one \\\lambda\\ means the same on
  every term: the lasso multiplier is `lambda * weight * u` and a
  ridge's `lambda * weight * u^2`. `u` is a linear column's standard
  deviation under the intercept-only fit's IRLS weights;
  `sqrt(p * (1 - p))` for a nominal level or interaction cell holding
  the share p of those weights; `sqrt(p1 + p2)` for a fused step between
  levels with shares p1 and p2; and, for a spline, one scale for the
  term, the root mean of its basis columns' variances, its ridge being
  `lambda * weight * u^2` times the squared second differences of its
  coefficients. `FALSE` sets every `u` to 1, the multipliers then being
  `lambda * weight`, as `glmnet`'s `standardize = FALSE`. Either way the
  `u` are computed once on the whole data, held fixed across
  cross-validation folds, and stored in `scale_weights`.

## Value

An `act_fit` object, a list whose fields include:

- `coefficients`:

  the named coefficient vector, the intercept first, then each term's
  columns in formula order;

- `lambda`:

  the penalty level of `coefficients`: the `lambda` given, the one
  cross-validation chose under `"cv"`, or the path's smallest under
  `"path"`;

- `family`:

  the family fitted (under `act_tweedie(NULL)` the Tweedie family at the
  chosen power);

- `nobs`:

  the number of rows kept, after the dropped ones;

- `n_iter`:

  the IRLS iterations of the final fit;

- `threads`:

  the worker threads the fit resolved and ran on;

- `deviance`:

  the model's deviance at the fit's coefficients, as
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) reports it;

- `tweedie`:

  present only under `act_tweedie(NULL)`: the chosen `power`, the `grid`
  of powers tried and their profile `loglik`;

- `path`:

  under `"path"` or `"cv"`, the path's `lambda`, `deviance`, `objective`
  and `coefficients` (one column per \\\lambda\\), as
  [`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md)
  returns them; else `NULL`;

- `cv`:

  under `"cv"`, a data frame of each \\\lambda\\'s out-of-fold
  `deviance`, its `se` and the per-`fold` deviances; else absent or
  `NULL`.

Its `objective` is the penalised objective the fit minimises, the
deviance plus twice the penalty (the deviance itself when nothing is
penalised). Its `empty_levels` lists, per factor term, the declared
levels (interaction cells) that had no rows, and per numeric term with
missing values `(missing)` when no kept row had one; `dropped` counts
the rows dropped. `scale` and `scale_weights` record the penalty's
scaling, and `lasso` and `ridge` the multipliers at the fit's
\\\lambda\\, one per solver coordinate (the steps of a fused term).

The fit keeps the environment it was called from (`call_env`), as well
as the formula's, which
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) keeps too:
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
and
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
evaluate the call's `data`, `offset` and `weights` there again, and
[`predict()`](https://rdrr.io/r/stats/predict.html) the terms in the
formula's. The global environment is saved as a reference, but
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) of a fit made inside
a function writes that function's frame with it, every object in it
included (a 500-row fit beside a vector of 5e6 doubles writes 40 MB).
Fit at top level, or remove large objects from the frame, before saving
such a fit.

## Details

A declared factor level with no kept rows (after rows with zero weight
or a non-finite offset are dropped) stays in the fit and is priced as
another level, by a fixed rule: an empty
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
level joins the more exposed of its nearest levels with rows (exposure
being the prior weights, ties toward the base), and a run of empty
levels joins one of them together; an empty
[`t_nominal()`](https://pedrobtz.github.io/zuactglm/reference/t_nominal.md)
level or
[`t_inter()`](https://pedrobtz.github.io/zuactglm/reference/t_inter.md)
cell joins the base, relativity 1. The fit lists them in `empty_levels`,
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_relativities()`](https://pedrobtz.github.io/zuactglm/reference/act_relativities.md)
and
[`act_tariff()`](https://pedrobtz.github.io/zuactglm/reference/act_tariff.md)
flag them, and [`predict()`](https://rdrr.io/r/stats/predict.html) gives
them the value of the level they joined. A `base =` that names an empty
level, or a factor term with fewer than two levels with rows, is refused
with `zuactglm_error_data`. In cross-validation a level with rows that
has none in a fold's training rows joins by the same rule in that fold;
a fold whose training rows lack a term's base is refused.

A missing value in a factor is a level of its own, `(missing)`, added
after the declared levels, which keep their order and include those with
no rows. In a
[`t_fused()`](https://pedrobtz.github.io/zuactglm/reference/t_fused.md)
term it is off the chain of adjacent levels: it joins the base, never a
neighbouring band, when its step is zero, when it has no kept rows, or
in a cross-validation fold whose training rows have no missing value.

A numeric term with `na = "level"` follows the same rule: when every row
with a missing value is dropped, it has no indicator column, and a
missing value is priced with the term at 0 (a spline at its lower
boundary knot, a linear term at 0), relativity 1 for the term;
`empty_levels` lists `(missing)` for it. A cross-validation fold whose
training rows have no missing value holds the indicator at 0.

The response must be finite and in the family's domain, checked as
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) checks it, by the
family's own `initialize`: a negative count for
[`poisson()`](https://rdrr.io/r/stats/family.html), an amount of zero or
less for [`Gamma()`](https://rdrr.io/r/stats/family.html) or
[`inverse.gaussian()`](https://rdrr.io/r/stats/family.html), a
proportion outside \[0, 1\] for
[`binomial()`](https://rdrr.io/r/stats/family.html), a negative amount
for
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md),
or a response a family cannot start from, is refused with
`zuactglm_error_data`. A two-column response
`cbind(successes, failures)` needs a binomial family and finite,
non-negative counts.

Each control is checked before the data is read: a value of the wrong
type or length, `NA`, or outside its range (a count above
`.Machine$integer.max` included) is refused with `zuactglm_error_data`.
Counts written as doubles, `maxit = 50`, are taken as integers. The
option `zuactglm.batch_size` (rows per accumulation batch, 4096 by
default) is a whole number \>= 1 too.

Every iteration limit that runs out is an error,
`zuactglm_error_converge`, never a warning: IRLS steps (`maxit`),
coordinate-descent sweeps per inner step (`inner_maxit`), and the line
search when no step lowers the penalised deviance. A step to a
non-finite deviance, or to means outside the family's domain (a negative
Poisson mean under the identity link, a probability above 1 under a log
link), is halved, as [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
halves it; a fit whose steps never return to the domain, or that reaches
a non-finite coefficient, is `zuactglm_error_converge` too. A
[`t_linear()`](https://pedrobtz.github.io/zuactglm/reference/t_linear.md)
term that is zero on every kept row, or a
[`t_spline()`](https://pedrobtz.github.io/zuactglm/reference/t_spline.md)
basis column whose span holds no value, has nothing to estimate it from
and is refused with `zuactglm_error_data`; in a cross-validation fold
whose training rows have such a linear column, it is held at 0.

## See also

Other fitting:
[`act_folds()`](https://pedrobtz.github.io/zuactglm/reference/act_folds.md),
[`act_groups()`](https://pedrobtz.github.io/zuactglm/reference/act_groups.md),
[`act_path()`](https://pedrobtz.github.io/zuactglm/reference/act_path.md),
[`act_refit()`](https://pedrobtz.github.io/zuactglm/reference/act_refit.md),
[`act_tweedie()`](https://pedrobtz.github.io/zuactglm/reference/act_tweedie.md),
[`predict.act_fit()`](https://pedrobtz.github.io/zuactglm/reference/predict.act_fit.md)

## Examples

``` r
# Unpenalised: the fit stats::glm() gives
fit <- act_fit(claims ~ t_nominal(region) + t_linear(bonus_malus),
  family = poisson(), offset = log(exposure), data = policies)
fit$coefficients
#>    (Intercept)   region south    region east    region west region central 
#>   -2.536542910    0.005195378    0.303026393    0.083267408   -0.279409131 
#> region islands    bonus_malus 
#>    0.017025126    0.008983095 

# Penalised, with the penalty chosen by cross-validation grouped by policy
fit <- act_fit(
  claims ~ t_fused(driver_age, monotone = "decreasing") +
    t_nominal(region, penalty = "lasso") + t_linear(bonus_malus),
  family = poisson(), offset = log(exposure), data = policies,
  lambda = "cv", group = policy_id, k = 3, nlambda = 5
)
fit$lambda
#> [1] 16.5278
```
