# RFC 0088: `zuactglm`, penalised GLMs for insurance pricing

Adopted from [RFC 0088](https://github.com/pedrobtz/packages/blob/a938b05c35a4518a23aa013da3fb7cd29325743f/rfcs/not-started/0088-zuactglm-penalised-glms-for-insurance-pricing.md)
on 2026-12-11. This file is the single source of truth for the design; the RFC
is now a pointer here.

- **Status:** Proposed. Merging this file adopts the design as the starting
  point for the package's own `.agents/design.md`; each decision in
  section 13 stays the maintainer's until the package repository records
  it. Nothing has been built: this is a plan drafted from published
  sources, not from a prototype.
- **Date:** 2026-12-10.
- **Packages:** `zuactglm` (not yet created; CRAN and GitHub availability
  of the name could not be checked from the session, Q1). No `Imports`.
  `Suggests: testthat, zuarrow, zujson` (`zujson` reads the tariff JSON
  back in tests; `zutable` and `zuqp` once released). Until `zuarrow` has a
  CRAN release it is fetched in CI through `Remotes: pedrobtz/zuarrow`
  (dropped at v0.1.0 readiness, D21). One shared object
  written in C, using R's own BLAS and LAPACK. No vendored code. MIT.
- **Platforms:** Linux, macOS and Windows, as any CRAN package with C.
- **Source:** the conversation of 2026-12-10. It asked which actuarial
  packages are used and missing, then which new statistical package
  would have the biggest impact, and settled on a penalised GLM engine
  for pricing: the model most non-life actuaries fit, which R covers only
  in pieces while Python has glum and the market is held by commercial
  tools. Published material read the same day (§17).

## 1. What zuactglm is

`zuactglm` fits the generalised linear models that set insurance premiums:
Poisson claim frequency, gamma severity and Tweedie pure premium, with
exposure offsets and weights, on portfolios of tens of millions of
policy-years. Its penalties do the work a pricing actuary does by hand:
they merge neighbouring levels of a factor, smooth a curve over driver
age, keep relativities monotone where the tariff must be, and drop terms
that carry no signal. Its output is what a tariff needs: one relativity
per level, a map of merged levels, and the evidence for each choice.

The one-line statement that governs every decision below:

> **Every penalty is a lasso or ridge on a reparametrised coefficient,
> with box constraints, solved by one engine.**

Section 4.2 explains why that one sentence covers fusion, smoothing and
monotonicity, and why it keeps the package small.

### 1.1 What zuactglm is not

- **Not a boosting or machine-learning package.** Gradient-boosted trees
  are `xgboost`'s and `lightgbm`'s. `zuactglm` produces a multiplicative
  tariff that a regulator, an underwriter and a rating engine can read.
- **Not a general GAM package.** `mgcv` fits far more model types. `zuactglm`
  fits the term types a tariff uses (§5.1), faster and at larger scale.
- **Not a rating engine.** It exports tariffs (§6.8); it does not serve
  quotes.
- **Not a credibility or mixed-model package** in v0.1.0. Random effects
  for very high-cardinality factors (vehicle model, postcode) are §14.

### 1.2 Where it sits among existing tools

| Tool | Penalties | Fuses | Monotone | Data | Licence |
| --- | --- | --- | --- | --- | --- |
| `stats::glm()` | none | no | no | memory | GPL |
| `glmnet` | lasso, ridge | no | bounds | memory | GPL |
| `mgcv` | smoothing | no | `scam` | memory | GPL |
| `smurf` | multi-type | yes | no | memory | GPL (Q2) |
| glum (Python) | lasso, ridge | no | yes | memory | BSD |
| Emblem, Akur8 | various | yes | yes | vendor | paid |
| `zuactglm` | multi-type, box | yes | yes | streamed | MIT |

Three facts from that table set the package's direction:

1. **glum shows the engine is a solved problem in Python.** It was built
   for many more rows than predictors apart from high-cardinality
   categorical features, benchmarks Poisson, gamma and Tweedie on an
   insurance dataset, and supports monotone constraints on splines and
   ordered categoricals. R has no equivalent.
2. **The fusion method exists in R as research code.** The multi-type
   lasso (arXiv 1810.03136) merges consecutive levels with a fused
   penalty and was demonstrated on insurance pricing. Its package is what a
   reference implementation looks like, not a production engine: in memory,
   no constraints, no streaming.
3. **What Akur8 sells is automation of exactly this**: penalised GLMs
   that group levels and smooth curves without manual banding. An open,
   auditable engine that does the same removes the main reason a
   pricing team runs R next to a commercial licence.

## 2. Scope

**In v0.1.0:**

- Families: Poisson, gamma, Tweedie with power in (1, 2), binomial and
  Gaussian. Log link for the first three, logit and identity for the
  others.
- Offsets and prior weights, both required by pricing (exposure as an
  offset in frequency models, claim counts as weights in severity).
- Term types (§5.1): linear, ordered factor with fusion, nominal factor,
  P-spline, two-factor interaction, and fixed (externally set
  relativities).
- Monotone constraints on ordered factors and splines.
- A regularisation path, cross-validation by group (policy, not row),
  and a refit without penalty on the selected structure (§6.5).
- Data in memory (a data frame) or streamed in batches
  (Arrow record batches through `zuarrow`), with one pass over the data
  per outer iteration (§4.3). A matrix is refused with a pointer to
  `as.data.frame()` (D43).
- Pricing outputs: relativity tables, merged-level maps, lift and Gini,
  tariff export, and a comparison between two model versions.

**After v0.1.0 (§14):** random effects, interaction search, double GLMs
for dispersion, frequency and severity fitted jointly.

## 3. Position in the `zu*` family

| | zuactglm |
| --- | --- |
| Role | provider; R API |
| R prefix | `act_` (sub-family); term constructors `t_*` |
| Info function | `zuactglm_info()` (BLAS, threads, build flags) |
| Root condition class | `zuactglm_error` |
| Public C prefix | `zag_` |
| From C | none in v0.1.0 |
| Hides symbols | yes |
| Vendored code | none |
| `Depends: R` | 4.1 |
| Language | en-GB |

`zuactglm_info()` returns character scalars `blas`, `lapack` and
`build_flags`. The numerical libraries come from the running R session;
`build_flags` records the package-specific C compiler flags (`PKG_CFLAGS`)
in the installed binary so diagnostics describe its build (2026-12-11).
Stage 6 adds thread information.

**Relationships:**

- **`zuarrow`** (RFC 0041): the streaming input. A fit can take a
  function that yields record batches, so data from Parquet (`qio`),
  DuckDB or a Delta table (`zulake`, RFC 0081) reaches `zuactglm` without
  being materialised. `zuactglm` itself depends on none of them.
- **`zutable`** (RFC 0074): accepted as input after v0.1.0 (D18); its fixed
  column types make the design matrix's construction checkable before the
  first pass.
- **`zurand`**: the counter-based generator would make fold assignment
  reproducible across machines. Not a dependency: folds are derived from
  a hash of the group key (§6.5), which needs no generator at all.
- **`zuqp`** (RFC 0011): a test oracle. Each penalised subproblem is a
  convex quadratic programme with bounds; `zuqp` solves the same problem
  independently and the two answers are compared (§9).
- **`zuxl`** (RFC 0087, proposed): a fitted model exported as R
  functions could price from Excel cells. Nothing in v0.1.0 depends on
  it.
- **The rule of the family**: no dependency outside base R and `zu*`
  packages in any field but `Suggests: testthat`. Comparisons with
  `glmnet`, `glm2` and `smurf` therefore run as a CI script outside the
  package (§9).

## 4. Architecture

### 4.1 Outer and inner loop

The fit is iteratively reweighted least squares with a penalised inner
problem, the structure glum and `glmnet` both use:

1. **Outer step** (one pass over the data). At the current coefficients,
   compute the working weights and working response, and accumulate the
   gradient and the Hessian of the quadratic approximation, `X'WX` and
   `X'Wz`, over all rows.
2. **Inner step** (no data). Minimise the quadratic approximation plus
   the penalty, under the box constraints, by coordinate descent on the
   K coefficients, starting from the current ones. A step that has not
   met `inner_tol`, relative to each coefficient (D26), within
   `inner_maxit` sweeps is
   `zuactglm_error_converge` (D12, D26).
3. Line search on the true penalised deviance; stop when its relative
   change falls below `tol` and, under a non-canonical link, the step
   moves no coefficient by more than `1e-4 * sqrt(tol)` relative (D47).
   A line search that finds no step lowering
   it is `zuactglm_error_converge` too (D26). A step to a non-finite
   deviance or to means outside the family's domain is halved, as
   `glm.fit()` halves it (D40).

Only the outer step touches rows. The inner step works on a K × K
matrix, so its cost is independent of the portfolio size.

### 4.2 One penalty engine

Every term is rewritten so that its penalty is a weighted lasso and/or
ridge on its own coefficients, and its constraint is a bound on them:

| Term | Reparametrisation | Penalty | Monotone |
| --- | --- | --- | --- |
| linear | none | lasso / ridge | sign bound |
| ordered, fused | level j = base + δ₁ + … + δⱼ | lasso on δ | δ ≥ 0 or ≤ 0 |
| nominal | level j against base | lasso / ridge | n/a |
| P-spline | B-spline coefficients | ridge on 2nd differences | 1st diffs ≥ 0 |
| interaction | product levels against base | lasso / ridge | n/a |
| fixed | none, enters as offset | none | n/a |

The fused lasso on adjacent levels becomes a plain lasso on the
differences δ, which is the known split-coding trick; monotonicity
becomes non-negativity of the same δ. A level merge is a δ set exactly
to zero. One coordinate-descent solver with per-coordinate penalties
and bounds therefore covers fusion, smoothing, selection and
monotonicity, and every new term type is a new reparametrisation, not a
new solver (D4). A fused term's `(missing)` level is one more such column,
its difference from the base (D28).

Nominal factors have no natural order to fuse along. v0.1.0 offers
lasso and ridge towards the base level. Fusion of nominal levels by the
two-step R2VF method (rank the levels with a first fit, then fuse along
that ranking) is a later addition, with the order stored in the model so
the merge is reproducible (§14).

### 4.3 Streaming

The outer step is a sum over rows, so it is computed batch by batch and
the partial sums are added. Memory is the K × K Hessian plus one batch,
whatever the number of rows. The design matrix is never stored: each
batch is encoded on the fly, with factor columns kept as level indices
so that their block of `X'WX` is accumulated as a diagonal and never
expanded into dummy columns. That holds in the level basis only: split
coding (§4.2) makes a fused factor's block dense. The engine accumulates
in the level basis and maps to the δ basis once per outer step with
prefix sums, at O(K²) cost (D13). Accumulation loops over term pairs
outside and rows inside, which measured 7× faster than row by row. Since
#39 the rows are taken in runs of a few hundred: each term's active column
is found once per run, and the pairs with a later term then go row by row
within the run, so that the separate cells' chains of additions overlap.
Each cell still receives its rows in order (D27).

For in-memory data, the same code runs over windows of the encoded
columns, read in place. A streamed source is assembled first (D21), so
one implementation serves both, and the streamed fit is not a second
code path to test (D6).

### 4.4 Determinism

A pricing model is audited, so the same data and settings must give the
same coefficients to the last bit at any thread count and any batch
size, on one platform build. Across platforms they agree to rounding
only: `exp` and `log` differ between glibc, macOS and Windows, and
compilers contract multiply-adds differently. Batches are split into
fixed blocks of rows that follow the global row index, so batch
boundaries never move a block; the block size is a compile-time
constant. Each block is summed by one thread, and the block sums are
added in block order, never by an OpenMP `reduction` or atomics; the
threads may split that addition by cell, since each cell still adds the
block sums in block order. The number of threads changes speed, never
results (D7).

Threads are OpenMP (D14): `$(SHLIB_OPENMP_CFLAGS)`, plus a `configure`
probe for `-Xclang -fopenmp -lomp` on macOS, as data.table and `zurand`
do; without OpenMP the same source builds serial with identical results.
Windows builds with R's flags too, and the tests require OpenMP wherever
R's flags are non-empty (D42).
`threads =` and an option set the count; `OMP_THREAD_LIMIT` is
respected, at most 2 threads under `_R_CHECK_LIMIT_CORES_`, one in a
forked child. No BLAS or LAPACK call runs inside the threaded outer
step: a multi-threaded BLAS is not reproducible across its own thread
counts, and LAPACK runs only on the main thread. Since #39 no IRLS step
calls the BLAS at all, since its idle worker threads spin and compete
with the fit's own (D27). A probe at K = 300 on 6
cores ran an outer pass 2.5× faster than one thread, which alone misses
§8.

### 4.5 Size limits

The dense K × K Hessian bounds K: 4 000 coefficients take 128 MB. That
covers a personal-lines tariff (tens of factors, tens to hundreds of
levels each). Factors with thousands of levels (vehicle model,
postcode) are the job of random effects (§14); v0.1.0 refuses a model
above `max_coef` with an error that says so rather than running out of
memory (D8, Q4).

The cap is `max_coef` alone, 4 000 by default; it is a limit on K, not a
byte budget, and no fit passes a memory budget to the accumulation. The
measured peak is about 6.3 · K² doubles at one thread (K = 1 500 added
128 MB, K = 3 000 added 451 MB over a bare R session, measured 2026-12-16
on macOS at one thread), of which `zag_init()`'s workspace is about
1.5 · K² and the rest R-side K × K copies; each extra thread costs about
0.5 · K² doubles. Each thread also holds `32 · max(2048, K) + 8 (K + 16)`
bytes of row scratch (D27). `zag_init()` can still lower its threads to
fit a budget it is given: the workspace is `(threads + 2) · (K(K+1)/2 + K)`
doubles for the running total, one block buffer per thread and the partial
block, each with its right-hand side, plus the row scratch, and one thread
runs whenever the dense Hessian's `K(2K+1) · 8` bytes fit;
`ctest/test_accumulate.c` checks that layout, and `act_accumulate_rows(budget
= Inf)` keeps that argument internal. K is counted
after empty levels and `t_fixed()` terms are dropped, from the terms'
widths before any spline basis is built (2026-12-17, #114: a `df = 3000`
spline allocated 923 MB before it was refused), and the error names
the largest terms (2026-12-17, #131: the three with the most coefficients
in its message, every term's count in the condition's `terms`, largest
first; the message had named none). The Hessian
sits behind an internal accessor (column, diagonal, gradient update), so
the §14 random-effects release can replace the store without touching
the solver (2026-12-17, #100: the accessor had served only the C tests,
and `zag_cd()` indexed the dense matrix itself; the solver now takes a
`zag_hessian` and reads it through `zag_column()`, `zag_diagonal()` and
`zag_update_gradient()` alone, static inline in
`src/core/zag_hessian.h`, with results unchanged to the bit).

## 5. Public R API (v0.1.0 shape)

### 5.1 Terms

```r
fit <- act_fit(
  claims ~ t_fused(driver_age_band, monotone = "decreasing") +
           t_spline(vehicle_age, df = 12) +
           t_nominal(region) +
           t_linear(bonus_malus) +
           t_inter(fuel, vehicle_power_band) +
           t_fixed(ncd_class, relativities = ncd_table),
  family  = poisson(),
  offset  = log(exposure),
  data    = policies,
  lambda  = "cv",
  folds   = act_folds(policies$policy_id, k = 5)
)
```

| Constructor | Meaning |
| --- | --- |
| `t_linear(x)` | numeric, one coefficient |
| `t_fused(f, monotone =)` | ordered factor, adjacent levels merge |
| `t_nominal(f)` | unordered factor, shrunk towards the base level |
| `t_spline(x, df =, monotone =)` | P-spline on a numeric variable |
| `t_inter(f, g)` | interaction of two factors |
| `t_fixed(f, relativities =)` | relativities set outside the model |

Each constructor but `t_fixed()` takes `penalty =` (`"lasso"`, `"ridge"`
or `"none"`; `"lasso"` or `"none"` for `t_fused()`, `"ridge"` or `"none"`
for `t_spline()`) and `weight =` (its penalty's multiplier), so one
variable can be left unpenalised while others are shrunk. A mix of the
lasso and the ridge on one term is a later version (§14, D43). `t_fixed()` covers filed
or regulated factors that the model must respect but not estimate: it
enters as an offset, and `predict()` includes it (D29).

`act_fit()` adds an implicit intercept column, as `glm()` does by default
(decision 2026-12-11: the base rate lives in the intercept, and
`predict.act_fit()` excludes the offset, giving rates per unit exposure,
while `predict.glm()` re-evaluates the offset in `newdata`; the `t_fixed()`
relativities are not the offset, D29).

### 5.2 Fitting and selection

| Function | Purpose |
| --- | --- |
| `act_fit(formula, family, data, ...)` | fit one model or a path |
| `act_tweedie(power)` | the Tweedie family |
| `act_folds(group, k)` | folds by group, from a hash (§6.5) |
| `act_path(fit)` | coefficients and deviance along λ |
| `act_refit(fit)` | unpenalised refit on the selected structure |
| `predict(fit, newdata, type =)` | link, response or relativity scale |

### 5.3 Pricing outputs

| Function | Purpose |
| --- | --- |
| `act_relativities(fit, term)` | relativity, group, s.e., interval per level |
| `act_groups(fit)` | which levels were merged, per term |
| `act_lift(fit, data, g, exposure)` | lift and double-lift tables |
| `act_gini(fit, data, exposure)` | ordered Lorenz Gini on held-out data |
| `act_compare(old, new, data, exposure)` | changes between two model versions |
| `act_tariff(fit, path)` | export relativities as CSV or JSON (§6.8) |
| `zuactglm_info()` | build and runtime facts |

## 6. Semantics

### 6.1 Families

Deviances, variance functions and links follow `stats::family`
conventions, and a `stats` family object is accepted where its link is
supported. `act_tweedie(power)` adds Tweedie. A power left as `NULL` is
estimated by profile likelihood over a grid on (1, 2), with the grid and
the chosen value stored in the fit (D9).

### 6.2 Offsets and weights

`offset` is on the link scale, so exposure enters as `log(exposure)`;
`weights` are prior weights. Rows with zero exposure or zero weight are
dropped and counted in the fit's summary, never silently. A negative or
non-finite weight is `zuactglm_error_data`, as `glm()` refuses it (D41). A declared
factor level left with no rows stays in the fit and is priced as another
level by a fixed rule, listed in the fit like the dropped rows (D25).

### 6.3 Base levels

The base of a factor is its most-exposed level unless `base =` says
otherwise, as pricing convention prefers, so relativities are read
against the largest segment. Merging never moves the base: a level
merged with the base gets relativity 1. Exposure here is the sum of the
prior weights over the kept rows, and the base must have rows: a
`base =` naming an empty level is `zuactglm_error_data` (D25).

### 6.4 Penalty scaling

Lasso weights default to the weighted-lasso form of column
standardisation, so that one λ means the same significance level on
every coordinate and every term type (D10). Let π_j be level j's share
of the null-fit IRLS weight (its exposure share for Poisson with a log
link). A nominal or interaction coefficient gets w_j = √(π_j(1 − π_j)),
which is what `glmnet`'s `standardize = TRUE` gives a 0/1 column. A fused
step δ_j, between levels j − 1 and j, gets the pairwise weight
w_j = √(π_{j−1} + π_j) of Bondell–Reich and Gertheiss–Tutz, as the
multi-type lasso uses: a rare level next to a large one is absorbed into
it. Linear terms are standardised, and a spline term by one scale for
the whole term, so that its bounds and its ridge stay on the B-spline
coefficients (D30). A ridge on a linear, nominal or interaction term has
the multiplier λ · v · w_j², v the term's `weight =`: it penalises the
standardised coefficient w_j β_j, as `glmnet`'s `standardize = TRUE` does,
so rescaling a linear variable changes nothing and a thin level is not
shrunk harder for being thin (D19, #121). λ_max = max |g_j| / (v_j w_j) over the lasso
coordinates, v_j the `weight =` of the coordinate's term, so that every
lasso coordinate is zero at λ_max whatever the term weights; a weight of 0
leaves a term unpenalised and out of the maximum (2026-12-16, #77). g is
the deviance gradient at the restricted fit, not at the intercept alone:
the lasso coordinates at 0, the unpenalised terms fitted, as `glmnet`
fits its `penalty.factor = 0` columns, and the ridge terms fitted under
their ridge at λ_max itself, so λ_max is the root of λ = max |g_j(λ)| /
(v_j w_j) (D44, #122). The w_j stay the intercept-only fit's.
The weights are computed once on the full data and held fixed across
folds; they use no response, so nothing leaks. `act_fit(scale = FALSE)`
gives unit weights instead: every w_j is 1, so the lasso multiplier is
λ · v, a non-spline ridge's λ · v and a spline's ridge λ · v · ‖Dβ‖², and
λ_max = max |g_j| / v_j, as `glmnet`'s `standardize = FALSE` and `smurf`'s
`pen.weights = "eq"`; the fit records `scale` (D43).

Unit weights already make thin levels the easiest to merge (shrinkage
λ / (π_j h)); standardisation removes that bias rather than adding to it.
A thin level still needs a larger effect to survive, since the threshold
scales with its standard error. A null probe (shares .5/.3/.15/.04/.01)
had the 1 % level enter first in 2 % of replicates with unit weights and
28 % with these.

### 6.5 Selection and refit

- **λ path.** From the smallest λ at which every lasso coefficient
  is zero (§6.4, D44), down a log grid. Warm starts along the path.
- **Folds by group.** All rows of a policy land in one fold, so renewals
  do not leak between training and validation. The fold is a hash of
  the group key, so it does not depend on row order or on a seed.
- **Selection.** `lambda = "cv"` picks the λ with minimum out-of-fold
  deviance, or the largest within one standard error with
  `rule = "1se"`.
- **Refit.** The penalty shrinks the relativities it keeps.
  `act_refit()` fixes the structure (which levels merged, which terms
  survived, which constraints bind) and refits without penalty, so the
  published relativities are unshrunk maximum-likelihood estimates on
  the chosen grouping (D5). Standard errors come from the refit.
- **Intervals.** `act_relativities(interval = "refit")`, the only value in
  v0.1.0, gives Wald intervals from the refit, labelled as conditional on
  the selected structure (D15). Relativities and their intervals need a
  log link (amended 2026-12-17, #104, D22): a fit with another link is
  refused, and `act_refit()` gives its link-scale Wald coefficients,
  standard errors and covariance. They ignore the selection step, as
  Emblem-style tables and regulator guidance expect; a lasso bootstrap
  has no coverage guarantee for fused levels under a CV-chosen λ, and 200
  replicates at the streamed target would take days. Levels merged with
  the base carry a flag, not a zero-width interval; the dispersion of
  every family but Poisson and binomial is Pearson's (D35). The fit stores the λ grid, rule, k and
  group key so a later `interval = "bootstrap"` (group-hash Poisson
  weights, no generator) adds a value, not a break.

### 6.6 Constraints

`monotone = "increasing"` or `"decreasing"` on `t_fused()` and
`t_spline()`. A constraint that binds is reported by `act_groups()`:
levels held equal by the constraint are shown differently from levels
merged by the lasso, because the two mean different things to a
reviewer.

### 6.7 Missing values

A missing value in a factor is its own level, `(missing)`, never a
dropped row. It is added after the declared levels, which keep their
order, their unused members and the `ordered` class; in a fused term it
is off the chain of adjacent levels, a step of its own from the base
(D28). A missing numeric value is an error unless the term says
`na = "level"`, which adds an indicator; the fit records whether the term
has one and scores later data with the same columns (D32). Pricing data
has missing values by design, and dropping rows changes the exposure base.

### 6.8 Tariff export

`act_tariff()` writes one table per term (variable, level, merged group,
relativity) and the base rate, as CSV, or as one JSON document that also
records the package version, family, link, Tweedie power and the
profile that chose it (2026-12-17, #109), formula, λ, whether the penalty
was scaled (§6.4), the data's row count and exposure, a hash of the
coefficient vector, and which file holds each term's table (D45). The
export is written beside its directory and renamed into place, replacing
a previous tariff whole and refusing a directory that holds anything
else (D46). A rating engine
needs only the tables; a reviewer needs the rest.

## 7. Errors and messages

`zuactglm_error` with subclasses `zuactglm_error_data` (types, missing
values, empty levels), `zuactglm_error_size` (§4.5) and
`zuactglm_error_converge`. Non-convergence is an error, not a warning:
pricing models are reused, and a warning in a log is easily missed.

## 8. Performance targets

On a laptop with 8 cores, for orientation until stage 1 has numbers:

| Case | Target |
| --- | --- |
| freMTPL2freq (≈678 000 rows), Poisson, 10 terms, 50-λ path | < 10 s |
| Same, 5-fold CV | < 60 s |
| 50 million rows streamed from Parquet, Poisson, 30 terms, one λ | < 15 min |
| Memory for the streamed case | < 1 GB |

Measured 2026-12-16 by the dispatch-only `bench` job of `compare.yaml`
([run 49765980822](https://github.com/pedrobtz/zuactglm/actions/runs/49765980822),
`tools/bench/fremtpl2.R`), on the r-actions Linux runner: 4 cores,
OpenMP, 4 threads resolved by the fits, the case study's ten-term model
(D24) with `inner_maxit = 10000L` (#37). Targets scaled by 8 / 4 (D24).

| Case | Target on 4 cores | Measured | Peak memory |
| --- | --- | --- | --- |
| 50-λ path | < 20 s | 134.9 s | 695 MB |
| 5-fold CV | < 120 s | 728.3 s | 826 MB |

Both were missed, by 6.7× and 6.1×; the targets stood and
[#39](https://github.com/pedrobtz/zuactglm/issues/39) tracked meeting
them.

Measured again 2026-12-16 after #39 by the same job and script
([run 49807646860](https://github.com/pedrobtz/zuactglm/actions/runs/49807646860)),
4 threads, with the default `inner_maxit` (D26):

| Case | Target on 4 cores | Measured | Peak memory |
| --- | --- | --- | --- |
| 50-λ path | < 20 s | 10.6 s | 552 MB |
| 5-fold CV | < 120 s | 49.9 s | 779 MB |

Both are met (D27). The runner's processor varies between runs (an AMD
EPYC 7763 and an Intel Xeon 6975P-C were both seen): two runs of one
commit measured the path at 19.1 s and 20.1 s before the last two changes
of D27. The streamed 50-million-row case is not measured in
v0.1.0: a batch source is still assembled in memory before the fit
(D21), so it would measure the assembly, not streaming.

## 9. Testing

Oracles, not coverage:

- **Optimality.** Every fit checks its own Karush–Kuhn–Tucker
  conditions: for each coordinate, the gradient of the deviance is
  inside the subdifferential of the penalty, respecting bounds. This
  oracle needs no other software and runs on every test fit. (2026-12-16,
  #91:) the test oracle shares nothing with the fit's stored system: it
  rebuilds the design from the call's data and the fit's levels, knots and
  cells, the gradient from the family's own functions, the §6.4 unit
  weights from an intercept-only `glm.fit()`, and the penalty and bounds
  from §5.1, §6.4 and D30, on each fused step and monotone-spline
  difference; a test-run binding of `act_fit()` applies it to every fit a
  test makes, except one read from a batch source, which D7 makes the
  in-memory fit, as reading the source again would change what the test
  counts. Reason: a check of the stored quadratic passed a penalty or a
  bound the solver used wrongly but consistently (#88). (2026-12-17, #129:)
  beside it, the solver's own residual of the stored inner system, at the
  fit's coefficients, is at most 1e-8 per coordinate once multiplied by
  s_j = min(1, √(H_11 / H_jj)), the scale the inner step test uses (D26):
  a residual is in gradient units, which a column's scale multiplies, so
  an absolute 1e-8 failed a correct lasso fit with covariates on a scale
  of 1e4, and a column no wider than the intercept's curvature is still
  held to the absolute 1e-8.
- **No penalty.** With every penalty off, coefficients match
  `stats::glm()` to 1e-8 relative on Poisson, gamma and binomial, and
  `glm()` with a Tweedie family from `statmod` on Tweedie (in the CI
  script, as `statmod` is not a family package).
- **Inner problem.** Small penalised quadratic subproblems with bounds
  (K ≤ 8, one at K = 10) are solved again by a base-R brute-force helper
  that tries every zero, bound and free-sign pattern, solves the free
  block with `solve()`, and keeps the feasible, sign-consistent candidate
  of least objective. Coefficients agree to 1e-9 and the zero and bound
  pattern exactly (D16). It chooses by objective alone, so it shares
  nothing with the KKT check. An objective tolerance alone is nearly
  vacuous: L-BFGS-B met 1e-10 with coefficients off by 9e-8. `zuqp`
  (RFC 0011) is added as a second oracle once it is released.
- **Lasso path.** On Gaussian and Poisson with linear terms only, the
  path matches `glmnet` (CI script), and so does a ridge (`alpha = 0`,
  #121).
- **Fusion.** On the multi-type lasso paper's setting, merged groups
  match `smurf` (CI script).
- **Streaming.** A streamed fit and an in-memory fit of the same data
  give bit-identical coefficients, at 1 and 8 threads (§4.4).
- **Invariance.** Permuting rows, relabelling factor levels and
  rescaling a linear variable change nothing that should not change.
- **Data.** freMTPL2 for the realistic cases, in the CI script and the
  README only, never shipped (D17, Q3). `freMTPL2freq.rda` and
  `freMTPL2sev.rda` are downloaded from GitHub `dutangc/CASdatasets` at
  commit `8a37c3c34990260d5ac374e3b0e0271b2f076413` (2024-09-17, 677 991
  rows, claim counts matching the severity table) with base R
  (`download.file()`, `tools::md5sum()`, `load()`; md5 freq
  `b67f5cf5849b5744b2ce1bc945e4dcc6`, sev
  `b1451983f587a51f612abf5e12863f06`), cached in CI by that SHA, credited
  to Dutang and Charpentier (doi:10.57745/P0KHAG). CASdatasets is GPL
  (>= 2) and the authors' deposit Etalab 2.0, so public CI and README
  results are allowed, but shipping the 9.3 MB file or a subsample in an
  MIT package is not. The published work and glum use the older 2017
  version (OpenML 41214); the 2024 one is chosen because a pure-premium
  case study needs counts that agree with amounts. CRAN-checked examples
  and the vignette use a synthetic stand-in with known bands, built by a
  base-R script, which also tests that a fit recovers its structure (the
  data set `policies`, D24).

## 10. Roadmap

The stages, their order and exit criteria are in [roadmap.md](roadmap.md).

## 11. Example: the case study in the README

A frequency model on freMTPL2 with driver age fused and monotone above
age 30, vehicle age as a spline, region as nominal, and bonus-malus
linear; a gamma severity model on the claims; their product as the
pure premium; relativity plots; and `act_compare()` against an
unpenalised `glm()` with hand-made bands. The point it makes: same
tariff shape, no manual banding, and the grouping comes with evidence.

## 12. Acceptance criteria for v0.1.0

- Every oracle in §9 passes in CI.
- §8's first two targets met on the r-actions Linux runner (scaled to
  its core count).
- The README case study runs end to end.
- `R CMD check --as-cran` clean on Linux, macOS and Windows; no
  `Imports`.

## 13. Decisions

Marked **(M)** when the maintainer decided it in the conversation and
**(C)** when this RFC decides it and the maintainer may overturn it.

- **D1 (M).** Build a penalised GLM engine for insurance pricing as the
  statistical package with the most actuarial impact.
- **D2 (M).** Family rules: no dependency outside base R and `zu*`
  packages; `Suggests: testthat` and `zu*` packages only.
- **D3 (M).** Name `zuactglm`: `act` marks the actuarial sub-family, as
  `pmx` marks pharmacometrics in `zupmxio`, `zupmxode` and `zupmxfit`.
  Functions carry the sub-family prefix `act_`, as those carry `pmx_`;
  term constructors stay `t_*`. Name availability is Q1.
- **D4 (C).** One coordinate-descent solver with per-coordinate lasso,
  ridge and bounds; every term type is a reparametrisation onto it.
- **D5 (C).** Published relativities come from an unpenalised refit on
  the selected structure, not from the penalised fit.
- **D6 (C).** One code path for in-memory and streamed data.
- **D7 (C).** Results are bit-identical across thread counts and between
  streamed and in-memory fits.
- **D8 (C).** Dense Hessian with a coefficient cap in v0.1.0;
  high-cardinality factors wait for random effects.
- **D9 (C).** Tweedie power estimated by profile likelihood when not
  given, recorded in the fit.
- **D10 (M, 2026-12-11).** Lasso weights standardised by default:
  √(π(1 − π)) for nominal levels, √(π_{j−1} + π_j) for fused steps (§6.4).
- **D11 (C).** The most-exposed level is the default base.
- **D12 (C).** Non-convergence is an error.
- **D13 (M, 2026-12-11).** Dense Hessian in the level basis, mapped to
  the δ basis per outer step, behind an accessor; the cap a memory budget
  (§4.3, §4.5). Blocked storage saved 2 % on a typical tariff.
  Amended 2026-12-16 (#49): the cap is `max_coef` alone, and a large K does
  not run on fewer threads before it is refused. A budget on the C
  workspace would bound the smaller part of the peak (about 1.5 · K² of
  about 6.3 · K² doubles; the rest is R-side K × K copies); the §8 1 GB
  streamed target has K of a few hundred; and a derived budget would
  silently run small models on one thread. §4.5 gives the measured peak in
  place of the byte formula.
  Amended 2026-12-17 (#100): the solver goes through the accessor. A
  review found `zag_cd()` indexing the dense matrix directly, the accessor
  used by the C tests alone, so the claim was untrue. Of the two fixes,
  routing the solver through the accessor or dropping the claim, the first
  was taken: it keeps this decision, which the §14 random-effects store
  relies on, and it changes one function whose arithmetic stays the same
  operations in the same order (the gradient update is the loop it
  replaced), so the fits stay bit-identical; the accessors are static
  inline, so a sweep pays no call per coordinate.
- **D14 (M, 2026-12-11).** OpenMP threads with a macOS `configure` probe;
  D7 narrowed to one platform build (§4.4).
  Amended 2026-12-16 (#86): R's `$(SHLIB_OPENMP_CFLAGS)` on every
  platform, Windows included, and the probe on macOS only, when R's flags
  are empty (D42).
- **D15 (M, 2026-12-11).** Refit Wald intervals only in v0.1.0, behind
  `interval = "refit"` (§6.5).
- **D16 (M, 2026-12-11).** The inner-problem oracle is a base-R
  brute-force helper until `zuqp` is released (§9).
- **D17 (M, 2026-12-11).** freMTPL2 downloaded at a pinned CASdatasets
  commit (2024 version), never shipped; a synthetic stand-in for CRAN
  (§9).
- **D18 (M, 2026-12-11).** Stage 4 split coding (D13) is implemented as a
  block-diagonal map M (lower-triangular ones per fused or monotone-spline
  term); the inner solver works in δ space and coefficients map back once per
  outer step. Spline terms accumulate a dense column-major block (stride -2);
  the first B-spline column is dropped because the basis sums to one, which
  keeps the unpenalised fit identified and makes monotone bounds on the kept
  coefficients bounds on every first difference of the full vector (§4.2).
- **D19 (M, 2026-12-11).** `act_groups()` reports a δ at zero as
  `"constraint"` when the term is monotone and `"lasso"` otherwise; a
  bound-tied pair shares a group (§6.6). The §6.4 weights are computed once
  from an intercept-only IRLS (gaussian: the prior weights exactly) and
  stored in `fit$scale_weights`; ridge on non-spline terms uses λw/w_j² so the
  penalty is on the standardised coefficient (§6.4, D10). Amended 2026-12-16
  (#121): the ridge multiplier on a non-spline term is λ · weight · w_j², as
  the stated reason requires and as `glmnet`'s `standardize = TRUE` has it,
  the lasso's scaling squared; λw/w_j² penalised β/w_j, so a Gaussian ridge
  slope moved from 0.774 to 0.885 when x was multiplied by 10 (§9's
  invariance oracle) and a nominal level's multiplier grew as 1/(π(1 − π)),
  the thin-level bias §6.4's scaling removes. A spline's ridge,
  λ · weight · s² · ‖Dβ‖², already multiplied by its scale (D30) and is
  unchanged. Oracles: the Gaussian closed form
  (X′WX + λ · diag(weight · w²))⁻¹X′Wy, the rescaled-x fit, and `glmnet`
  `alpha = 0` in tools/compare/glmnet.R, on Poisson without an offset and on
  Gaussian, where the null fit's IRLS weights are constant and so w_j is
  `glmnet`'s sd; `glmnet`'s gaussian family divides its ridge λ by the
  response's sd, so that comparison scales the response to sd 1.
- **D20 (M, 2026-12-11).** Stage 5: λ_max = max |g_j|/w_j at the null fit (gradient of the IRLS quadratic there); the path is a log grid from λ_max with warm starts. Folds are a pure function of the group key: amended 2026-12-17 (#107), the fold is FNV-1a-64 (in C, `zag_key_folds`) over the key's canonical UTF-8 text, a number's being its `%.17g` digits whatever its storage type and `-0` that of 0, with the hash's high and low 32 bits xor-ed, mod k, plus 1; each distinct key is hashed once. It was a polynomial hash mod 2^31-1 of `as.character()`'s bytes, hashed row by row in R: with k = 31 a short key's fold depended on its last byte only (1:20000 filled 10 of 31 folds), the double 1e5 ("1e+05") and the integer 100000 fell in different folds, and a latin1 key in another fold than the same UTF-8 text. FNV-1a's multiply leaves bit i of the state depending on bits 0..i only, so its low bits alone would give k = 2 a fold set by the parity of the bytes' low bits; the xor-fold brings the high bits down. Every CV fit's folds changed. `lambda = "cv"` holds the §6.4 weights fixed across folds, refits at the chosen λ, and stores the path and CV table in the fit; `act_path()` reads them. `act_refit()` collapses merged fused levels and drops all-zero terms, refits unpenalised, and takes Wald SEs with Pearson dispersion for gaussian/gamma/Tweedie (§6.5, D5). Tweedie `power = NULL` is chosen by the profile log-likelihood of the compound Poisson-gamma mixture with Pearson dispersion over a 0.1 grid on (1, 2), stored in `fit$tweedie` (D9). Amended 2026-12-16: the profile's density, weights and degrees of freedom by D34 (#55), and the refit's dispersion and covariance by D35 (#61). Amended 2026-12-16 (#77): λ_max divides by each coordinate's whole lasso multiplier, the term's weight times w_j (§6.4); w_j alone was right only at weight 1, and a weight of 0.25 left two coefficients non-zero at "λ_max". Amended 2026-12-16 (#122): the gradient is taken at the fit of the intercept, the unpenalised terms and the ridge terms, not at the intercept-only fit (D44).
- **D21 (M, 2026-12-11).** Stage 6: a batch-function `data` is assembled
  (data frames rbind-ed, zuarrow stream handles converted with
  `zuarrow::arrow_to_r`) and run through the same engine as in-memory data —
  one code path (D6). The threaded accumulation combines per-thread partials in
  block order, so results are bit-identical across thread counts and batch
  sizes (D7); the serial no-OpenMP build is identical by construction, since
  the configure probe falls back to one thread. Threads resolve as
  argument > `zuactglm.threads` option > cap, where the cap is the OpenMP
  maximum narrowed by `OMP_THREAD_LIMIT`, `_R_CHECK_LIMIT_CORES_` (2) and
  forked children (1) (D14); the resolved count is stored in `fit$threads`
  and reported by `zuactglm_info()`. The solver itself stays on the main
  thread: no BLAS/LAPACK call runs inside the parallel region. `zuarrow`
  sits in `Suggests` with `Remotes: pedrobtz/zuarrow` while it has no CRAN
  release, so CI's installers fetch it from GitHub; the `Remotes:` line is
  dropped at v0.1.0 readiness (same rule as `zutable`, D18).
  Amended 2026-12-17 (#95): the function returns a data frame or a list of
  batches and is called once per read, never until exhausted; one that
  returns a bare data frame is called a second time and refused with
  `zuactglm_error_data` unless the second result is `identical()`.
  Reason: a generator yielding one chunk per call was fitted on its first
  chunk alone, 6 667 of 20 000 rows, without a word. A list of batches is
  whole by its shape and is read once.
- **D18 (M, 2026-12-11).** `zutable` input waits until after v0.1.0, as
  `zutable` has no release yet (§2, §14).
- **D22 (M, 2026-12-11).** Stage 7: a relativity is on the response scale,
  `linkinv(intercept + coef) / linkinv(intercept)` (= `exp(coef)` for a log
  link), and `predict(type = "relativity")` is the response over the base rate
  `linkinv(intercept)`; `act_tariff()` exports the refit's per-term tables
  (D5) plus the base rate as CSVs (numbers at `%.17g`: 17 significant
  digits, which a correctly rounded parser turns back into the same double;
  amended 2026-12-16, #12: R's `read.csv` is exact only where its long double
  has a 64-bit mantissa, as `R_strtod` accumulates in it, and can be one ulp
  off on builds without long double, on arm64 macOS and under valgrind; the
  JSON's numbers are the same text, and `zujson` reads them exactly on every
  platform, so no format change) and one JSON document recording version, family, formula, λ,
  kept row count, total exposure (`sum(exp(offset))` over kept rows,
  amended 2026-12-16, #29) and an FNV-1a-64 hash over the little-endian
  IEEE-754 bytes of the exported coefficient vector, computed exactly (#28).
  `act_lift()` is the lift over near-equal groups of the predicted rate
  (largest first), double-lift crossing those groups with the first factor
  term's levels (amended 2026-12-16, #81: row i of n ranks into group
  ceiling(i g / n), and a block of tied rates goes wholly to the group of
  its middle row, ceiling((first + last) / 2), so a group can be empty;
  ties are broken by the summed values, so the table is bit-identical under
  a row permutation, §9. Reason: cutting a tie block by row order moved a
  factor-only model's lift by up to 0.4 when the rows were shuffled); `act_gini()` is the ordered Lorenz Gini, observed losses
  against exposure with rows sorted by predicted rate, tied rates as one
  block, summed in an order independent of the rows' (#81). Exposure in both is an explicit `exposure =` argument, by default
  `exp(offset)` for a log link with an offset and 1 per row otherwise, never
  the weights; predicted counts include the offset (amended 2026-12-16, #29:
  the weights are not exposure in the usual `offset = log(exposure)`
  frequency model, and a Gini of the predictions alone cannot rank models
  on a holdout);
  `act_compare()` reports per-level old/new relativity with status
  unchanged/moved plus both Ginis. `zujson` joins `Suggests` as the JSON
  reader for the round-trip test (on CRAN, no Remotes).
  Amended 2026-12-17 (#104): `act_relativities()`, `act_compare()` and
  `predict(type = "relativity")` refuse a fit whose link is not log with
  `zuactglm_error_data`, as `act_tariff()` does, pointing to
  `act_refit()` for the link-scale Wald coefficients, standard errors and
  covariance. Reason: under another link `linkinv(intercept + coef) /
  linkinv(intercept)` changes with the other terms' levels and the offset,
  so it is not a relativity, and its delta-method interval misleads: under
  the inverse links the standard error was negative and the bounds
  reversed (400 of 400 replications), and under logit at base
  probabilities of 0.3 to 0.6 the coverage fell to 0.84. Under the log
  link the ratio is `exp(coef)` and matches `confint.default` to 4e-8.
- **D23 (C, 2026-12-16).** `act_refit()` of a streamed fit calls the batch
  source again and assembles it as `act_fit()` does (D21), so the refit of a
  streamed fit is the in-memory refit to the bit (D6, D7); the source must
  yield the same rows on every call, and one that fails, or no longer gives
  the fit's kept-row count, is `zuactglm_error_data`. The refit never recodes
  the data: a collapsed fused term or a lasso-merged nominal term becomes a
  nominal term that carries its raw-level to group map, applied at encode
  time, so `predict()` on the refit's fit scores raw data and refuses a raw
  level the map lacks (#30). Reason: recoding a stream would need a second
  data path, and a recoded fit cannot price new rows.
- **D24 (C, 2026-12-16).** Stage 8. The synthetic stand-in is the data set
  `policies` (20 000 policy-years, Poisson claims with four driver-age
  bands, two regional effects, a vehicle-age curve and a bonus-malus slope),
  built by the base-R script `inst/scripts/policies.R`. The script is
  installed, so `tests/testthat/test-policies.R` can check that the shipped
  data is its output and that a cross-validated fit recovers the bands.
  Shipping a data set rather than generating it in each vignette chunk lets
  the examples and the vignette share one documented truth. The case study
  caps exposure at one year, as the published work does. It writes §11's
  "driver age fused and monotone above age 30" as two fused terms on
  `pmin(age, 30)` and `pmax(age, 30)` with the shared base level 30, the
  second monotone increasing: with bonus-malus in the model, frequency
  rises with age after 30 (decreasing fused the term away entirely). The model has ten terms: those two, a
  vehicle-age spline, bonus-malus and log density linear, region and brand
  nominal with a lasso, area and power fused, and fuel nominal. §8's
  targets are for 8 cores, so on a runner with c cores the target is
  scaled to target × 8 / c. Reason: §12 asks for
  the targets "scaled to its core count" without saying how, and threads
  divide the accumulation's time by the core count at best.
- **D25 (M, 2026-12-16).** Empty factor levels (#36). Every declared level
  of a factor term stays in the fit's structure. A level with no kept rows
  (after the drops of §6.2) is taken out of estimation before encoding by
  a fixed rule, applied through the term's level map (the machinery of
  D23), so the C core never sees it, K is counted without it (§4.5) and a
  streamed fit is the in-memory fit to the bit. The rule: an empty
  `t_nominal()` level, and an empty `t_inter()` cell, joins the base
  (relativity 1); a maximal run of consecutive empty `t_fused()` levels
  joins one level, the nearest level with rows below or above the run,
  whichever is more exposed (exposure as for the base, §6.3: the prior
  weights of its kept rows), the one on the base's side when the two are
  equal, and the only one when the run ends the level order. An
  interaction is coded by cell for this, so an empty cell is not a
  column. The fit lists the empty levels per term in `empty_levels`;
  `act_groups()` flags them (column `empty`) and types the step that joins
  one `"empty"`; `act_relativities()` flags them (column `empty`, and an
  empty nominal level is `merged_with_base`); `act_tariff()` writes a row
  for every declared level, an empty one priced as the level it joined,
  and records them in the JSON (`empty_levels`); `predict()` gives a row
  at an empty level the value of the level it joined. A `base =` naming an
  empty level, a nominal or fused term with fewer than two levels with
  rows, and an interaction with no cell with rows outside its bases are
  `zuactglm_error_data`; a single-level term is not dropped, as the design
  never said it would be. In cross-validation a level with rows that has
  none in a fold's training rows joins by the same rule in that fold, by
  the fold's exposure, while the §6.4 weights stay the full data's; the
  join is held by fixing solver coordinates at zero (the joined level's
  own coefficient, or for a split-coded fused term the step inside the
  joined group), and the fold's validation rows are scored at the joined
  level. A fold whose training rows lack a term's base is refused, as the
  term cannot be estimated against it. Reason: dropping the level leaves
  the tariff unable to price a band a rating engine will see, and
  `predict()` refuses it; letting the penalty set the value is not
  identified, and coordinate descent stalls along the flat direction.
- **D26 (C, 2026-12-16).** Inner convergence (#37). The inner solver
  reports whether coordinate descent met `inner_tol` (no coefficient moving
  by more than it in a sweep) within `inner_maxit` sweeps, and a step that
  did not is `zuactglm_error_converge`; so is an IRLS line search that
  finds no step lowering the penalised deviance (it used to return the
  current coefficients as converged) and an intercept-only fit for the
  §6.4 weights or λ_max that does not converge. Each inner solve starts
  from the current IRLS coefficients rather than zero. `inner_maxit`
  defaults to 100 000 sweeps, was 1000, and `act_refit()` runs under the
  fit's own limits. Measured with the warm start: the case study's
  frequency fit needs up to 4 525 sweeps per inner step (a 61-level fused
  term), a ridge spline with eight columns 1 410, and a five-level fused
  term with one thin level 1 022, so 1000 was below what ordinary fits
  need. Reason: the sweep count is set by the conditioning of the fused δ
  and spline blocks, not by K, so a stopping rule of the same precision
  needs as many sweeps and a looser one would weaken the tolerance (the
  case study's fit meets KKT to 4e-13 relative, tools/compare/fremtpl2.R);
  the limit only guards against a stalled solve, and at O(K²) per sweep
  100 000 sweeps take about a second for the case study's 124
  coefficients.
  Amended 2026-12-17 (#103): the inner step has converged when no
  coordinate update in a sweep moves β_j by more than `inner_tol` ·
  (|β_j| + s_j), s_j = min(1, sqrt(H_11 / H_jj)) as in D47 (1 where
  H_jj ≤ H_11), H the inner system's H + Q, computed once per solve, in
  the solver's coordinates. The absolute rule tested a linear coefficient
  in its covariate's units: correlated lasso covariates multiplied by
  1e-7 did not converge in 100 000 sweeps, because one ulp of a
  coefficient of 1e6 exceeds 1e-12, and multiplied by 1e2 to 1e4 they
  stopped 2.4e-7 to 3e-6 from the optimum, short of §9's 1e-8, while the
  relative KKT check passed (1e-9). The rule is Dennis and Schnabel's
  relative step test. The cap at 1 keeps intercept, indicator, δ and
  spline coordinates no looser than before, at most (1 + |β_j|) times, so
  thin levels keep their precision, which glmnet's H_jj·Δβ² < thresh·dev0
  would relax. D47's `+ inner_tol` becomes `+ inner_tol · (|c_j| + s_j)`.
  The test reads only the inner system, so D7 holds.
- **D27 (C, 2026-12-16).** Performance (#39). Profiled on one thread, the
  50-λ case study path took 274.6 s: 43 % building the linear predictor
  in R, 32 % accumulating, 11 % copying batches out of the data frame,
  with 7.2 IRLS steps and 13 linear predictors per λ; coordinate descent
  was negligible. Seven changes, none of which moves a result of the
  previous code by more than its convergence tolerance. (1) The linear
  predictor is computed in C (`zag_eta`), each row the base plus its
  terms in term order, each product formed in a loop of its own and added
  in the next, as R's vector arithmetic does, so that no compiler fuses
  the two into one multiply-add (GCC does across statements in its GNU
  mode) and it equals the R computation to the bit
  (tests/testthat/test-eta.R); the accumulation reads windows of the
  encoded columns in place rather than copied batches. (2) On a path or a
  CV fold each λ starts from the previous λ's linear predictor, means and
  deviance, and its first step uses the quadratic accumulated at the
  previous λ's last step, so it needs no pass over the rows; a warm start
  line-searches its first step, and one whose penalised deviance is not
  finite starts cold as before. Steps per λ fell to three, two of them
  accumulated. (3) A batch that starts on a block boundary goes to the
  threads whole; the first block of each batch used to be summed on one
  thread. (4) The kernel takes rows in runs and pairs row by row within a
  run (§4.3), in per-thread scratch: for each non-block term the active
  column, its triangle start, value and weighted value, and for each
  block column the weighted value, `max(2048, K)` cells per kind. A row
  at a base level adds to trash cells that are never read. Every cell
  receives the same products in the same order, so the sums equal the
  previous kernel's to the bit; one accumulation over freMTPL2 fell from
  0.253 s to 0.134 s on one thread. (5) An IRLS fit forms the offset plus
  fixed terms once, and under a log link the means serve as `mu.eta`.
  After these five the path took 28.3 s on one thread, and 17.2 s to
  20.1 s on the runner over three runs, at the target. (6) For
  `poisson()` and `Gamma(link = "log")`, recognised by the bodies of their
  functions (`act_family_code()`), the means, working weights and
  responses and the deviance residuals are formed in C, one operation at
  a time as the R functions form them, so they equal those functions'
  results to the bit (tests/testthat/test-family-c.R, also for whole
  fits); R still sums the residuals. This also spares the dozen 5 MB
  vectors each IRLS step left for the garbage collector. Other families,
  the Tweedie among them, keep their R functions: R's `^` would have to
  be matched case by case. (7) The step's small dense products, the
  δ-basis map `t(M) H M` and `t(M) g`, `M c` and the spline penalty's
  product, run in plain C loops on the calling thread instead of R's
  `%*%`. On the runner a one-thread path took 25.6 s with 59.7 s of user
  time, and four threads gained only 1.3×: each `%*%` went to OpenBLAS,
  whose worker threads, once woken, spin for a while, and they competed
  with the accumulation's threads and the serial steps between. With
  these loops the products round differently from the BLAS's (on the
  freMTPL2 path coefficients move by at most 3.7e-13 and the deviance by
  1.8e-16 relative); within a build they are the same on every run, and
  `t(M) H M` is now exactly symmetric. No BLAS call remains in an IRLS
  step; LAPACK still solves an unpenalised fit (§4.4). Reason: §8's
  targets, met on the 4-core runner at 10.6 s and 49.9 s.
- **D28 (M, 2026-12-16).** Missing factor values (#41), decided from an
  expert review. `act_factor()` keeps the declared levels, their order and
  the `ordered` class, and appends `(missing)` last, so declared unused
  levels survive and D25 applies to them. In a `t_fused()` term
  `(missing)` is outside the fusion chain: it has its own split
  coefficient γ = β(missing) − β(base), one more row and column of the δ
  map, a tree with one edge from the base. The term's lasso acts on γ as on
  a fused step, with the pairwise weight √(π_miss + π_base) (§6.4), and the
  solver is unchanged (D4). γ has no monotone bound
  (`act_fused_below_base()` gives it `NA`). `(missing)` is never the
  default base of a fused or nominal term; `base = "(missing)"` on a fused
  term is `zuactglm_error_data`. D25's empty runs are taken on the chain
  alone, and join chain neighbours only; a `(missing)` level with no kept
  rows (every missing row dropped) joins the base, as does `(missing)` in
  a CV fold with no NA in its training rows (γ pinned at zero). If the
  training data has no NA, `(missing)` is not in the structure, and
  `predict()` on an NA is `zuactglm_error_data` naming the term. In
  `t_nominal()` `(missing)` is an ordinary level, though never the default
  base; `t_inter()` takes it as an ordinary level, its default bases
  unchanged. `act_groups()` puts `(missing)` in the base's group when γ =
  0, and in a group of its own, numbered after the runs, otherwise, so
  groups are no longer only contiguous runs; a zero γ is typed `"lasso"`
  even in a monotone term. `act_refit()`'s level map, `act_relativities()`
  and `act_tariff()` follow those groups. Reason: missing is not an
  ordinal value. Chaining it to an end band lets the lasso merge "unknown"
  with an arbitrary band, and forces it into the monotone order. smurf has
  no rule to copy: it drops NA rows, and `addNA()` makes the factor
  unordered.

- **D29 (M, 2026-12-16).** `predict()` includes the `t_fixed()` relativities
  in every type (#46). A `t_fixed()` term is a rating factor of the tariff
  (filed or regulated), not exposure; only the call's `offset` is excluded.
  `type = "response"` is the rate per unit exposure including the fixed
  relativities, `"link"` includes `log(relativity)`, and `"relativity"` is the
  response over `linkinv(intercept)`, so it includes the fixed factor's
  relativity. `act_lift()` and `act_gini()` therefore rank by and predict
  with the fixed relativities. Reason: a rate that left out a filed factor
  would not be the tariff's rate, and the fit's score equations hold only
  with the factor in.
- **D30 (C, 2026-12-16).** Spline scaling and penalty (#57, #67). A
  `t_spline()` term keeps its raw B-spline basis in every fit. Its §6.4
  standardisation is one scale s for the term: s² is the mean of its basis
  columns' variances under the null-fit IRLS weights, stored as the unit
  weight of each of its coefficients in `fit$scale_weights`, so it is held
  fixed across CV folds like the other weights. The ridge is
  λ · weight · s² · ‖Dβ‖², with D the second differences of the full
  coefficient vector, its dropped first coefficient at 0 (D18); a monotone
  term bounds the first differences of that same vector. Reason: each
  column used to be divided by its own weighted sd, so the solver's
  coefficients were β_j · sd_j, and the bounds and the differences acted on
  them: where the sds varied along the basis an "increasing" fit could fall
  or be over-constrained, and the coefficients meant something else when the
  model had a penalised term. One scale keeps λ's strength close to the
  previous one when the sds are similar, and with no per-column scaling an
  unpenalised spline beside a penalised term no longer has a missing
  scaling to apply (#67). The previous ridge also left out the second
  difference through the dropped coefficient, so the curve's bend at the
  left end was not penalised.
- **D31 (C, 2026-12-16).** Spline values outside the boundary knots (#56).
  A `t_spline()` value beyond the fit's boundary knots (the range of its
  values by default) is priced at the nearer boundary knot: the encoding
  clamps x into the boundary knots before evaluating the basis, so
  `predict()` and everything built on it (`act_lift()`, `act_gini()`,
  `act_compare()`) hold the curve constant beyond them, the usual tariff
  convention. A fit refuses a kept row outside its own boundary knots, as
  `knots =` narrower than the data gives, with `zuactglm_error_data`; rows
  the fit drops are not checked. User knots must be finite and are taken
  sorted, as `splineDesign()` sorts them. Reason: outside the boundary
  knots `splineDesign(outer.ok = TRUE)` returns a zero row, which with the
  first column dropped is the curve's value at the left end, so a value
  above the training maximum was priced as the minimum. Refusing new
  values would leave a holdout unscoreable for one policy older than the
  training data, and the cubic's own extrapolation is unstable and would
  break a monotone constraint.
- **D32 (C, 2026-12-16).** A numeric term's missing-value indicator (#58).
  Each `t_linear()` and `t_spline()` term records in the fit's structure
  whether it has an indicator (`na`, `"level"` or `"none"`), decided once at
  fit time. Encoding against the structure adds the indicator exactly when
  the fit has one: newdata without a missing value keeps the column at 0,
  and a missing value of a term whose fit has none is `zuactglm_error_data`
  naming the term. The coefficient names come from one helper built from
  the term and its structure, the indicator `x(missing)` before the term's
  own columns, used by the fit, `predict()` (which compares the names, not
  only their count), `act_refit()` and `act_tariff()`. In `act_refit()` a
  numeric term whose own coefficients are zero and whose indicator is not
  keeps the indicator alone, as `glm(y ~ ... + is.na(x))` would. `act_tariff()`
  refuses a fit with a live indicator, as it refuses a surviving numeric
  term, since its tables have no row for a value that is not missing.
  Reason: the indicator used to be added whenever the data being encoded
  had a missing value, so a missing value in another term shifted the
  columns silently, a clean holdout was refused, and the refit and tariff,
  naming coefficients without the indicator, dropped it and priced the
  missing rows at the base rate.
- **D33 (C, 2026-12-16).** A numeric term's missing values in the fit
  (#68). A `t_spline()` with `na = "level"` takes its default knots from
  the observed kept values, and a missing value is placed at the lower
  boundary knot, where the basis row is zero once its first column is
  dropped (D18), so the indicator is the whole of a missing value's effect
  against the curve's reference; a spline with no observed value is
  `zuactglm_error_data`. A `t_linear()` puts it at 0, as before. When every
  row with a missing value is dropped, the indicator has no kept rows and
  is not a column: as D28 joins an empty `(missing)` factor level to the
  base, a missing value is priced with the term at 0 (relativity 1 for the
  term), the structure records the indicator as `"empty"`, and
  `empty_levels` lists `(missing)` for the term, which also lists
  `character(0)` for a numeric term whose indicator has rows. A
  cross-validation fold whose training rows have no missing value pins the
  indicator at 0, as D28 pins γ. Reason: the fill used to be 0 before the
  quantile knots were taken, so 0 became a boundary knot and the curve an
  extrapolation from it (coefficients near ±42, a ridge fit that did not
  converge in 100 000 sweeps), and an indicator with no kept rows was an
  all-zero column, so the Hessian was singular.
- **D34 (C, 2026-12-16).** The Tweedie profile likelihood (D9, #55).
  `fit$tweedie$loglik` is the log-likelihood under the Tweedie density
  with mean μ: the compound Poisson–gamma with N ~ Poisson(λ) claims,
  λ = μ^(2−p)/(φ(2−p)), each gamma with shape (2−p)/(p−1) and scale
  φ(p−1)μ^(p−1), and P(0) = e^(−λ). A row of prior weight w has the
  dispersion φ/w. φ is Pearson's statistic over n − k degrees of freedom
  for k coefficients, as `summary.glm()` takes it (it was n − 1). The
  series over the claim count is summed in logs from its largest term,
  near j = y^(2−p)/(φ(2−p)) (Dunn and Smyth 2005), outward on each side
  until a term is below e^(−40) of that one; its log terms are concave in
  j, so nothing beyond is larger. Reason: each claim had a gamma with
  shape 1/(2−p) and scale φ(2−p), free of μ, so the density's mean was
  μ^(2−p)/(2−p) and data simulated at p = 1.5 chose 1.4; a prior weight
  multiplied the log-density rather than dividing the dispersion; and 200
  terms summed outside logs underflowed to −Inf on claim amounts. The
  test oracle had copied the formula; it is now the distribution's
  moments, a `dpois()`/`dgamma()` series in the tests, and
  `mgcv::ldTweedie()` at statmod's fits in tools/compare/tweedie.R.
  Amended 2026-12-16 (#69): the profile is taken over the fit's kept rows,
  with its offset and weights, so a dropped row never reaches it; a grid
  with no finite log-likelihood is `zuactglm_error_data`.
- **D35 (C, 2026-12-16).** Refit standard errors (#61). `act_refit()`
  estimates the dispersion by Pearson's statistic over n − k degrees of
  freedom for every family but `poisson()` and `binomial()`, as
  `summary.glm()` does: the quasi families, gaussian, gamma, inverse
  Gaussian, Tweedie and any other family `act_family()` accepts. The
  covariance is in the coefficients' own basis: where the refit keeps a
  term split-coded (a monotone spline, D13), Cov(β) = M Cov(δ) M′. A solver
  coordinate the refit holds at its bound (a monotone step at zero, a
  signed linear coefficient at zero) is a constraint that binds, part of
  the selected structure (§6.5): its row and column of Cov(δ) are zero, k
  counts the free coordinates only, and `at_bound` flags the coefficient,
  so the standard errors are those of `glm()` on the design with the tied
  columns merged, conditional on the structure as D15's intervals are. The
  refit stores its `dispersion`. Reason: the quasi families and the inverse
  Gaussian had dispersion 1, so their intervals were too narrow
  (quasipoisson's standard errors 0.65 of glm()'s on the issue's data), and
  a monotone spline's covariance was Cov(δ) under β's names. Amended
  2026-12-17: the covariance is the inverse of the IRLS Hessian at the
  refit's coefficients, one pass over the rows after IRLS stops, not the
  last step's Hessian, accumulated at that step's start, which the deviance
  test leaves up to sqrt(tol) behind the coefficients; on a monotone spline
  it was 4e-8 from a settled glm(), and agreed with glm() at epsilon =
  1e-14 only where the two IRLS runs stopped alike, not without long double.
- **D36 (C, 2026-12-16).** A streamed factor's levels (#60, amends D21).
  Before the batches are bound, every factor column is given one level set:
  the order consistent with each batch's own level order, by a topological
  sort of the precedence each batch's adjacent levels give. An ordered
  factor must be ordered in every batch, and every step of the sort must be
  forced: batches that order two levels both ways, or that never order two
  levels against each other (one batch with `low < mid`, another with
  `mid < high` is enough; `low` alone and `high` alone is not), are
  `zuactglm_error_data`. An unordered factor takes the level seen first at
  an open choice or a cycle. A column that is a factor in one batch and not
  in another, unless all missing, is refused. A declared level that no
  batch carries is not in the streamed fit, as the batches cannot say it
  exists. Reason: `rbind()` takes levels in order of appearance, so a level
  the first batch lacked, as a per-batch arrow dictionary lacks it, moved to
  the end of the chain and fused with the wrong neighbour, and the streamed
  fit was not the in-memory fit (D7). Requiring the same levels in every
  batch would refuse every per-batch dictionary.
- **D37 (C, 2026-12-16).** The refit's training data (#74, extends D23).
  A fit stores `fingerprint`, FNV-1a-64 (in C, `zag_hash`) over its kept
  rows' design as the C core reads it (each term's encoded column: values,
  level codes, spline basis block), the fixed terms' offsets, and the
  response, prior weights and offset; each vector is tagged with its type
  and length and hashed as little-endian bytes, so the value is the same on
  every platform. `act_refit()` without `data =`, and so
  `act_relativities()` and `act_tariff()`, encodes the data it re-reads
  against the fit's structure and refuses a fingerprint that differs with
  `zuactglm_error_data`, after the kept-row count check. Data with an equal
  fingerprint gives the fit the same equations, so a column the model does
  not read may change, and a value beyond a spline's boundary knot moved
  further out is the same design (D31); rows in another order are not, as
  they change the sums' order (D7). A fit without a fingerprint, saved
  before it, is not checked. Reason: the row count let any data of the same
  size through, and the tariff then described another model; recomputing
  the deviance at the fit's coefficients, the cheaper alternative, cannot
  be compared to the bit with the fit's own.
- **D38 (C, 2026-12-16).** A monotone fused term in the refit (#78, amends
  D23). `act_refit()` refits a collapsed `t_fused()` term with a monotone
  constraint as a fused term on its groups, unpenalised, with the same
  bound: the groups in level order are its chain, its map takes each raw
  level to its group, and a `(missing)` level in a group of its own is the
  group `(missing)`, off the chain and unbounded (D28). A step the bound
  holds at zero in the refit ties two groups, a binding constraint that D35
  holds fixed in the covariance and flags in `at_bound`, so the refit is the
  maximum-likelihood fit with the tied groups merged. A collapsed term
  without a constraint stays a nominal term on its groups, as D23 says, and
  its `(missing)` group is labelled the same way. Reason: §6.5 has the refit
  fix "which constraints bind", and a nominal refit published relativities
  that broke the declared order whenever the lasso's shrinkage, not the
  bound, had kept the penalised fit monotone. Amended 2026-12-16 (#79): a
  refit's collapsed term also carries the raw base and the raw levels with
  no rows, and the refit of a refit's fit composes its map with the term's
  own, so the map always starts from the raw levels; `act_relativities()`
  and `act_tariff()` of the refit's `fit` give a row per raw level, the
  tables of the fit it came from (byte-identical when no bound binds in the
  refit). They used to give a row per group, labelled by its number.
- **D39 (C, 2026-12-16).** Empty cross-validation folds (#70). With
  `lambda = "cv"` every one of the k folds of the kept rows' group keys must
  hold rows; a fold with none is `zuactglm_error_data`, naming the empty
  folds and asking for a smaller k. Folds are not dropped. Reason: an empty
  fold fitted on every row and entered the CV mean and its standard error as
  a zero deviance, so the curve was biased and `rule = "1se"` could choose
  the null model; dropping such folds would make the fit's k differ from the
  k asked for and from the k it stores for a later bootstrap (§6.5), while a
  group hash leaves a fold empty only when there are few groups per fold, too
  few for cross-validation to choose λ well.
- **D40 (C, 2026-12-16).** Zero curvature, NaN and invalid means (#66,
  extends D12 and D26). In the C solver a coordinate with no curvature
  (H_jj + ridge_j ≤ 0, an all-zero column of X'WX, whose gradient is then 0
  too) takes the projection of 0 onto its bounds rather than 0 / 0, and a
  non-finite coefficient ends the solve unconverged, with a NaN KKT residual;
  the IRLS reports either as `zuactglm_error_converge`. An IRLS step to a
  non-finite deviance, or to a linear predictor or means outside the
  family's domain (its `valideta()` and `validmu()`), is halved as
  `glm.fit()` halves it, the cold first step too, and a step that never
  returns to the domain is `zuactglm_error_converge`. An all-zero column
  never reaches the solver from the data. In the fit's own kept rows a
  `t_linear()` term whose values are all 0, or a spline basis column whose
  span holds no value (user knots), is `zuactglm_error_data`, as D25
  refuses a factor term with fewer than two levels with rows and §6.4's
  scaling a constant penalised term. In a cross-validation fold whose
  training rows hold a linear column at 0 throughout (a flag whose ones all
  sit in the fold's validation rows), its coordinate is pinned at 0, as D33
  pins an indicator, and the validation rows are scored with it at 0.
  Reason: 0 / 0 passed every convergence test as NaN, so a fold without the
  flag and links whose steps leave the domain ended in a base-R error; a
  data error names the term, where a singular Hessian or a silent zero
  coefficient would not; and a column the fold lacks but the data has is a
  gap of the fold, not of the data.
- **D41 (C, 2026-12-16).** Prior weights and the controls (#82, amends
  §6.2). A negative or non-finite prior weight is `zuactglm_error_data`, in
  `act_fit()` and when `act_refit()` reads the weights again, as `glm()`
  refuses a negative weight; a weight of 0 still drops its row, counted
  (§6.2). Every control of `act_fit()` is checked before the data is read,
  with `zuactglm_error_data` naming it: the counts `maxit`, `inner_maxit`,
  `max_coef`, `nlambda` (each from 1), `k` (from 2), `threads` and the
  option `zuactglm.batch_size` are whole numbers up to
  `.Machine$integer.max`, stored as integers; `tol` and `inner_tol` are
  finite and > 0; `lambda.min.ratio` is in (0, 1); `lambda` is one finite
  number ≥ 0, `"path"` or `"cv"`; `start` is finite; `rule` and the term
  constructors' choices are taken as `match.arg()` takes them, partial
  matches included; a term's `weight` is one finite number ≥ 0, 0 leaving
  it unpenalised (§6.4); a `base` is one level name. A constructor may be
  written `zuactglm::t_linear()`. Reason: a negative weight is an error in
  the data that dropping hid, and an infinite one was dropped the same way;
  a count written as a double failed inside the C solver, `nlambda = 2.5`
  gave a path of three λ values and two columns, `lambda.min.ratio = 2` an
  increasing grid, and strings compared as numbers.
- **D42 (C, 2026-12-16).** How OpenMP is built and how the tests know it
  is on (#86, amends D14 and D21). `src/Makevars` is `src/Makevars.in`
  with `$(SHLIB_OPENMP_CFLAGS)` in `PKG_CFLAGS` and `PKG_LIBS`, as Writing
  R Extensions asks, and `src/Makevars.win` carries the same flags, so
  Windows builds with OpenMP. `configure` probes only on macOS and only
  when R's own flags are empty: it compiles and runs a call of
  `omp_get_max_threads()` with `-Xclang -fopenmp -lomp`, using R's `CC`,
  `CFLAGS`, `CPPFLAGS` and `LDFLAGS`, in a `mktemp -d` directory under the
  build directory that it removes (and `cleanup` removes one an interrupted
  run left). The tests take the expectation from R, not from the build:
  where R's `Makeconf` has a non-empty `SHLIB_OPENMP_CFLAGS`, or
  `ZUACTGLM_EXPECT_OPENMP=true` is set, `zuactglm_info()$openmp` must be
  `TRUE`, and the build flags must hold R's. A test that needs a second
  thread (bit-identity across thread counts, the `OMP_THREAD_LIMIT` and
  `_R_CHECK_LIMIT_CORES_` caps, the forked child) skips visibly on a serial
  build or one core and asserts that the fit ran on more than one thread
  otherwise; its data spans more than one 1024-row block.
  `tools/ci-run-tests.R` prints `zuactglm_info()`. `ctest/` stays serial,
  since its mutation and allocation-failure jobs instrument one thread.
  Reason: the probe hard-coded `-fopenmp`, ignored `CPPFLAGS` and
  `LDFLAGS`, and wrote fixed paths in `/tmp`, which raced between installs
  and failed on a `noexec` `/tmp`; and on a serial build every thread test
  passed with one thread, so a probe that failed silently on Linux would
  have left D7 untested while CI stayed green. R's `Makeconf` is set when R
  is built, so a failed package build cannot make the expectation vanish.

- **D43 (C, 2026-12-16).** Unit penalty weights, matrix data and penalty
  mixes (#85, decided from an expert review). `act_fit(scale = TRUE)` takes
  one logical, anything else being `zuactglm_error_data`. `scale = FALSE`
  sets every §6.4 unit weight to 1 through the engine's `unit_w_override`,
  so the lasso multiplier is λ · v, a non-spline ridge's λ · v and a
  spline's ridge λ · v · ‖Dβ‖², and λ_max = max |g_j| / v_j; `fit$scale_weights`
  are then all 1, the same in every fold. The fit stores `scale`, and
  tariff.json records it (true for a fit saved before it existed). Oracles:
  the scaled fit with each linear term's weight 1/u, to 1e-10; the
  multipliers equal to λ · weight exactly; λ_max from `glm()`'s null fit;
  the Gaussian closed form; CV against fits on each training fold, which
  need no weights carried over; tools/compare/glmnet.R against
  `standardize = FALSE` directly, with no weight = 1/sd; and
  tools/compare/smurf.R at equal λ against `pen.weights = "eq"`, the groups
  exactly and the coefficients to smurf's precision, beside the merge
  sequence of the scaled fit, which smurf cannot weight. Matrix data is
  deleted from §2, and its refusal says to use `as.data.frame()`: every term
  but `t_linear()` and `t_spline()` needs factors, which a numeric matrix
  cannot hold, and a design-matrix interface is §15's "Not taken". Penalty
  mixes move to §14 with the planned API `penalty = c(lasso = a, ridge = b)`
  for linear, nominal and interaction terms, and §5.1 offers `"lasso"`,
  `"ridge"` or `"none"`: the engine already applies both penalties to one
  coordinate, but the ridge scaling had to be right first (#121), and a
  ridge on fused steps δ and a lasso on a spline are undefined. Reason:
  §2, §5.1 and §6.4 promised all three and the code had none of them.

- **D44 (C, 2026-12-16).** λ_max's null fit (#122, amends D20). λ_max is
  max |g_j| / m_j over the lasso coordinates, m_j their multiplier (the
  term's weight times w_j), with g the gradient of deviance / 2 at the
  restricted fit: every lasso coordinate of positive weight held at 0 and
  every other coordinate fitted, by the engine's own IRLS with those
  coordinates pinned and their bounds kept, and g recomputed by one more
  pass at the converged coefficients. An unpenalised term, a term of weight
  0 included, is fitted freely, which is `glmnet`'s rule for
  `penalty.factor = 0`. A ridge term, and a spline under its default ridge,
  is fitted under its ridge at λ itself, so g depends on λ and λ_max is
  the root of φ(λ) = max |g_j(λ)| / m_j − λ. The search starts at the
  intercept-only gradient's λ, takes one fixed-point step λ = max |g_j(λ)| /
  m_j from it, doubles or halves until φ changes sign, and closes the
  bracket by regula falsi in its Illinois form to 1e-10 relative, the upper
  end returned, where φ ≤ 0, so every lasso coordinate is zero at λ_max
  (about a dozen restricted fits, warm-started; one fit without a ridge
  term, none beyond the null fit when only the intercept is free). It never
  fits at λ = 0: a ridge level without claims has no finite unpenalised
  fit, and a search started there failed at `maxit = 15` where every fit of
  the path converges. A search that brackets no root or does not close in
  200 steps is `zuactglm_error_converge` (D12);
  no data is known to reach either, since the gradient stays bounded as λ
  grows (the ridge terms tend to their null space) and the Illinois steps
  close any bracket of a continuous φ.
  The §6.4 weights stay the intercept-only fit's (D19). Reason: the
  intercept-only gradient put λ_max above the true one when an unpenalised
  term carried signal, by a factor of 11 in the test's data, wasting
  the path's first points and measuring `lambda.min.ratio` from the wrong
  reference, and it moved λ_max either way when a ridge term did. Holding
  the ridge terms at 0 or fitting them unpenalised is simpler, but neither
  is the smallest λ that zeroes every lasso coordinate (each off by more
  than 1e-3 relative in the test), and since every `t_spline()` has a ridge
  by default that would be most pricing models. Oracles: λ_max against the
  gradient at `glm()` on the unpenalised terms (linear, nominal, a spline
  basis, a weight-0 lasso term), to 1e-8; with a ridge linear term and a
  ridge spline, λ_max against the gradient at the fit without the lasso
  terms at λ_max, scaled and unscaled; every lasso coefficient zero at
  λ_max and one non-zero at λ_max (1 − 1e-6); a ridge level without claims
  at `maxit = 15`; `glmnet` with
  `penalty.factor = 0` on one column in tools/compare/glmnet.R, λ_max to
  1e-8 and the path to 1e-6.

- **D45 (C, 2026-12-16).** Tariff file names (#62, amends §6.8 and D22).
  The table of the k-th term of the formula is `tariff_<k>_<label>.csv`,
  the label being the term's expression (`act_relativities()`'s
  `variable`) with every byte outside `A-Za-z0-9_.-` replaced by `_` and
  cut to 32 bytes; `base_rate.csv` and `tariff.json` keep their names.
  `tariff.json` states the rule in `file_naming` and maps each term to its
  file in `files` (`term`, `variable`, `file`), and its `tables` stay keyed
  by variable. k ends at the first `_` after `tariff_`, so two names never
  match, even ignoring case; the names are short, of characters every
  filesystem accepts, and no stem is a Windows device name (`CON`, `NUL`,
  ...) as each starts `tariff_`; the label's bytes are taken as R holds
  them, not translated, so the name is the same in any locale. Two factor
  terms of one variable cannot reach the export, as their refit is
  aliased. Reason: the file name was the label itself, so `Area` and
  `area` wrote one file on macOS and Windows, with the other's table, and
  a label with `/` or `"` could not be written. Appending k only on a
  collision would keep the common names but needs a rule for a sanitised
  label that equals another's, and a rating engine reads the map anyway.

- **D46 (C, 2026-12-16).** How a tariff is written (#80, amends §6.8).
  `act_tariff(fit, path)` writes every file into a new hidden directory
  beside `path` (in its parent, so the rename stays on one filesystem) and
  renames that directory to `path`. `path` may not exist (it is created,
  with its parents), be an empty directory, or hold a previous tariff: a
  `tariff.json` that starts `{"package":"zuactglm"`, a `base_rate.csv`
  and files named by D45's rule, nothing else; that directory is renamed
  aside, the new one renamed into place, and the old one removed (or put
  back if the second rename fails), so for a moment `path` is absent but
  it never holds a mix. Any other content, a file at `path` included, is
  `zuactglm_error_data` before anything is written, and so is a write
  that fails, which removes the new directory and leaves `path` untouched.
  Reason: writing in place left a previous export's tables beside the new
  ones, which a rating engine reading every CSV priced from, and an I/O
  failure part-way left a new table next to the old `base_rate.csv`. Clearing
  only the files the old `tariff.json` lists would need a JSON reader, and
  would leave a directory that mixes a tariff with other files, which the
  rule refuses instead; a refusal costs the caller one `unlink()`, a wrong
  deletion costs their file.

- **D47 (C, 2026-12-16).** The IRLS stop rule (#123, amends §4.1 step 3).
  IRLS has converged when the relative change of the penalised deviance,
  |Δdev| / (|dev| + 0.1), is below `tol`, as `glm.fit()` tests its
  `epsilon`, and, when the link is not canonical, the whole step (the
  inner solution minus the current coefficients, in the solver's
  coordinates) moves no coefficient c_j by more than
  1e-4 · sqrt(`tol`) · (|c_j| + s_j) + `inner_tol` · (|c_j| + s_j)
  (amended 2026-12-17, #103: the inner solver's resolution is relative
  too, D26, and an absolute `+ inner_tol` held a coefficient in a
  covariate's units to below its ulp). s_j =
  min(1, sqrt(H_11 / H_jj)), H the IRLS Hessian and H_11 the intercept's,
  is the coefficient that moves the linear predictor by one in
  IRLS-weighted root mean square, so a covariate on a wide scale is held
  on the link scale; a column whose H_jj is below double precision of
  H_11, a level whose means have run to the family's floor, is not
  tested. A link is canonical when μ'(η) / V(μ) is constant (checked at
  three means): IRLS is then Newton's method and converges quadratically,
  and the deviance test alone left those fits 1e-12 from the optimum, so
  their results are unchanged. `maxit` defaults to 100, was 50. Reason:
  Fisher scoring on a non-canonical link (Gamma, inverse Gaussian, quasi
  and Tweedie under the log link) converges linearly, and near the
  optimum the deviance is quadratic in the coefficients, so a deviance
  change of 1e-12 left them about 1e-7 from it (1e-6 on the freMTPL2
  severity and pure premium fits), short of §9's 1e-8; a tighter
  deviance test asks for changes below double precision. Measured with
  the step factor at 1e-4 against 1e-3: the freMTPL2 Gamma(log) severity
  model on hand bands takes 37 IRLS steps (23 before, 33 at 1e-3), with
  λ = 5 on the case study's terms 49 (29, 41), a Tweedie(1.6) pure
  premium on hand bands 22 (12, 20), and the #123 test's Gamma(log) fit
  34 (19) at 1e-10 relative to the settled `glm()` (1.6e-6 before);
  1e-3 left up to 1e-8 where the rate was 0.9 a step, 1e-4 keeps 100
  times above the round-off floor of the step (1e-12 relative on 680 000
  rows), and the Poisson frequency fits, path and CV take the same steps
  as before (a test of every link added one step to each fit, 31 % on
  the case study's 20-λ path). 49 steps is why `maxit` doubled. A step
  test on the linear predictor instead needs a pass over the rows, and a
  test of the step scaled by sqrt(H_jj) alone never ends for a level of
  zero claims, whose IRLS weight stops at the family's floor of the mean.
  Oracle: `glm()` at `epsilon = 1e-14` is itself 1e-8 to 1e-7 from the
  optimum on these links, so the tests' `glm_tight()` restarts it from its
  own coefficients until a Fisher step moves none by 1e-11 relative;
  every unpenalised family to 1e-8 relative in each coefficient
  (gaussian, poisson, quasipoisson, binomial with 0/1 and `cbind()`
  responses, Gamma, inverse.gaussian and quasi(mu²) with the log link,
  Tweedie); a Tweedie level of zero amounts, which runs off towards -Inf,
  converges (64 steps, `glm()` 55) with the other coefficients those of
  the fit without its rows, and fails at `maxit` without the skipped
  column; tools/compare/glm.R against `statmod`'s Tweedie the same way.

- **D48 (C, 2026-12-17).** What `act_compare()` compares (#112, amends
  D22). The relativities are the published ones, each fit's refit (D5),
  one refit per fit (#101); the new fit's are divided by its relativity at
  the old fit's base level when its table has that level, so `new` is on
  the old base. The Ginis are of the fits as given, as `act_gini()` scores
  them, both at one exposure: the caller's `exposure =`, else the old fit's
  default (D22). Reason: two fits that price alike on different bases were
  reported `"moved"` at every level by one constant ratio, and each Gini on
  its own fit's default exposure (0.0447 against 0.0603, 0.0569 on a shared
  one) ranked the exposures as much as the models. The refit's Gini was the
  alternative; the fits' own keep `act_compare()`'s pair equal to
  `act_gini()` of the same fits, and the refit is what the tables already
  show.

- **D49 (C, 2026-12-17).** A fused term needs a factor (#105, amends
  §5.1). `t_fused()` on a character vector is `zuactglm_error_data` at fit
  time, naming the term; an unordered factor is still taken in its level
  order, and `predict()` still reads a character column against the fit's
  levels. Reason: `factor()` sorts a character vector alphabetically, so
  the bands `5-10`, `10-20`, `20-30` became the chain `10-20, 20-30, 5-10`
  and the lasso fused non-adjacent bands without a word. Documenting the
  alphabetical order was the alternative, but a fused term is defined by
  its order (§4.2), and a factor is how R declares one; `t_nominal()` has
  no chain and keeps accepting character vectors.

- **D50 (C, 2026-12-17).** Repeated default spline knots (#113, extends
  D40). A `t_spline()` without `knots =` whose boundary and interior
  quantile knots are not strictly increasing is `zuactglm_error_data`,
  naming the term and pointing to a smaller `df` or `knots =`. Reason: with
  70 % of the values at 0 the quantiles repeat at the lower boundary, the
  basis is rank-deficient, and the fit failed as
  `zuactglm_error_converge` ("the weighted Hessian is not positive
  definite"), or as a zero column with a message about user knots. Taking
  unique quantiles and lowering `df` with a note was the alternative, but
  it changes the number of coefficients the call asked for and the fit has
  no place for a note; a refusal says what to change, as D40 refuses other
  columns with nothing to estimate them from.

- **D51 (C, 2026-12-17).** How a forked child is detected (#108, amends
  D14). `R_init_zuactglm()` records the process id, and `zag_forked()`
  compares `getpid()` with it, so a fork of the process that loaded the
  package resolves to one thread; on Windows, which has no fork, it is
  always `FALSE`. Reason: `parallel`'s `isChild()` is unexported, and
  reaching it through `get()` evades the `:::` check without making it an
  interface; it may change without notice. Documenting the dependency was
  the alternative. The process id cannot see a fork made before the
  package was loaded that then loads it itself, which `isChild()` saw for
  `parallel`'s own forks: that limit is accepted, as the parent then never
  ran this package's threads, though another package's OpenMP use in the
  parent could still leave the runtime unusable in the child.

- **D52 (C, 2026-12-17).** The environments a fit keeps (#102). A fit
  keeps `call_env`, the frame `act_fit()` was called from, and its
  formula's environment, and `act_fit()`'s help says so and what it costs
  when saved: the global environment serialises as a reference, a
  function's frame whole (a 500-row fit beside 5e6 doubles writes 40 MB).
  Reason: the refit re-reads the training data by evaluating the call's
  `data`, `offset` and `weights` where they were written (D23, D37), so it
  needs the frame, and `predict()` needs the formula's environment, as
  `glm()` keeps it in its terms. Storing only the bindings those
  expressions name was the alternative: it would snapshot the data at fit
  time, so a refit would no longer re-read it (D37), it would write the
  training data into every fit made in a function, and it would not help
  the usual case, a formula written in the call, whose environment is that
  same frame.

## 14. Later versions, in the order they are expected

- **Penalty mixes** (an elastic net on one term), deferred by D43:
  `penalty = c(lasso = a, ridge = b)` on `t_linear()`, `t_nominal()` and
  `t_inter()`, the multipliers a · λ · v · w_j and b · λ · v · w_j² on each
  coordinate, which the solver already takes together. Not on `t_fused()`,
  where a ridge on the steps δ is undefined, nor on `t_spline()`, where a
  lasso on the B-spline coefficients is.
- **Fusion of nominal factors** by R2VF ranking then fusion, the order
  stored in the model.
- **Random effects** (credibility) for factors with thousands of levels,
  with a sparse or block Hessian in place of the dense one. Moving the
  R-side K × K copies into C would also make a single memory budget
  meaningful (D13, #49).
- **Interaction search**: rank candidate two-way interactions by score
  test on the residuals of a main-effects fit.
- **Double GLMs**: a second linear predictor for Tweedie dispersion.
- **Joint frequency and severity**: shared terms, one tariff.
- **`zutable` input** (§3), once `zutable` is released (D18).
- **Excel**: price from cells through `zuxl` if RFC 0087 is adopted.

## 15. What glum, smurf and the commercial tools contribute

- **glum**: the IRLS-plus-coordinate-descent structure (§4.1), keeping
  factor blocks diagonal instead of expanding dummies (§4.3), and
  monotone constraints on splines and ordered factors (§6.6).
- **smurf / the multi-type lasso**: a different penalty per term type,
  and fusion of adjacent levels as the replacement for manual banding
  (§4.2).
- **R2VF** (Ben Dror, 2025): ordering nominal levels by a first fit so
  they can be fused too (§14).
- **Emblem and Akur8**, as far as their public descriptions go: the
  outputs a pricing team expects (relativity tables, lift, version
  comparison, tariff export) and the idea that grouping should be
  automatic and explained. No method was taken from either.
- **Not taken:** glum's dependency on a separate matrix library, and
  `glmnet`'s in-memory design matrix.

## 16. Open questions

- **Q1.** Answered 2026-12-11: free on CRAN; the repository is
  `pedrobtz/zuactglm`.
- **Q2.** Answered 2026-12-11: `smurf` 1.1.8 is on CRAN, GPL (>= 2);
  compared against only in the CI script.
- **Q3.** Answered 2026-12-11 by D17 (§9 Data).
- **Q4.** Answered 2026-12-11 by D13 (§4.5).
- **Q5.** Answered 2026-12-11 by D15 (§6.5).
- **Q6.** Answered 2026-12-11 by D10 (§6.4). glmnet's default is in fact
  scaled; glum and `smurf` are the unscaled ones.

## 17. Sources and verification

Read on 2026-12-10: glum's benchmark documentation (design for many
more rows than predictors apart from high-cardinality categoricals;
insurance benchmarks with gamma, Poisson and Tweedie; monotone
constraints on splines and ordered categoricals; comparison against
sklearn, skglm, `glmnet`, h2o and celer); the multi-type lasso paper
(arXiv 1810.03136) and its use with a fused penalty in a workers'
compensation pricing study (arXiv 2206.15244); the PyPI description of
`insurance-glm-cluster`, which implements R2VF (arXiv 2503.01521) with
the split-coding trick; a survey of Tweedie and Poisson-gamma GLMs in
pricing (European Actuarial Journal, 2021); and the `savvyGLM2`
shrinkage paper and `MStweedie` paper as related work. Not verified:
name availability, the `smurf` package details, `CASdatasets`'
licence, and the commercial tools' internals (Q1–Q3).
