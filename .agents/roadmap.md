# zuactglm: roadmap

Status: draft 2026-12-11. Implements [design.md](design.md); replaces the
stage table that was its §10.
Target: v0.1.0, the first release (r-universe, then CRAN when decided).
Tracking: [v0.1.0 (#1)](https://github.com/pedrobtz/zuactglm/issues/1),
with one sub-issue per stage.

## Stages

| Stage | Title | CI | Issue | Pull request | Done |
| --- | --- | --- | --- | --- | --- |
| 0 | [Package identity](#stage-0--package-identity) | quick | [#2](https://github.com/pedrobtz/zuactglm/issues/2) | [#16](https://github.com/pedrobtz/zuactglm/pull/16) | 2026-12-11 |
| 1 | [C accumulation core](#stage-1--c-accumulation-core) | full | [#3](https://github.com/pedrobtz/zuactglm/issues/3) | [#17](https://github.com/pedrobtz/zuactglm/pull/17) | 2026-12-11 |
| 2 | [Families and unpenalised IRLS](#stage-2--families-and-unpenalised-irls) | quick | [#4](https://github.com/pedrobtz/zuactglm/issues/4) | [#18](https://github.com/pedrobtz/zuactglm/pull/18) | 2026-12-11 |
| 3 | [Penalised inner solver](#stage-3--penalised-inner-solver) | quick | [#5](https://github.com/pedrobtz/zuactglm/issues/5) | [#19](https://github.com/pedrobtz/zuactglm/pull/19) | 2026-12-11 |
| 4 | [Fused and spline terms](#stage-4--fused-and-spline-terms) | quick | [#6](https://github.com/pedrobtz/zuactglm/issues/6) | [#20](https://github.com/pedrobtz/zuactglm/pull/20) | 2026-12-11 |
| 5 | [Path, grouped CV and refit](#stage-5--path-grouped-cv-and-refit) | quick | [#7](https://github.com/pedrobtz/zuactglm/issues/7) | [#21](https://github.com/pedrobtz/zuactglm/pull/21) | 2026-12-11 |
| 6 | [Streaming and threads](#stage-6--streaming-and-threads) | full | [#8](https://github.com/pedrobtz/zuactglm/issues/8) | [#22](https://github.com/pedrobtz/zuactglm/pull/22) | 2026-12-11 |
| 7 | [Pricing outputs and tariff export](#stage-7--pricing-outputs-and-tariff-export) | quick | [#9](https://github.com/pedrobtz/zuactglm/issues/9) | [#23](https://github.com/pedrobtz/zuactglm/pull/23) | 2026-12-12 |
| 8 | [Case study, benchmarks and vignette](#stage-8--case-study-benchmarks-and-vignette) | quick | [#10](https://github.com/pedrobtz/zuactglm/issues/10) | [#40](https://github.com/pedrobtz/zuactglm/pull/40), [#45](https://github.com/pedrobtz/zuactglm/pull/45) | 2026-12-16 |
| 9 | [Assurance](#stage-9--assurance) | quick | [#11](https://github.com/pedrobtz/zuactglm/issues/11) | [#50](https://github.com/pedrobtz/zuactglm/pull/50) | 2026-12-16 |
| 10 | [Full CI](#stage-10--full-ci) | full | [#12](https://github.com/pedrobtz/zuactglm/issues/12) | [#53](https://github.com/pedrobtz/zuactglm/pull/53) | 2026-12-16 |
| 11 | [v0.1.0 readiness](#stage-11--v010-readiness) | full | [#13](https://github.com/pedrobtz/zuactglm/issues/13) | [#54](https://github.com/pedrobtz/zuactglm/pull/54) | 2026-12-16 |
| 12 | [Review](#stage-12--review) | full | [#14](https://github.com/pedrobtz/zuactglm/issues/14) | [#125](https://github.com/pedrobtz/zuactglm/pull/125), [#127](https://github.com/pedrobtz/zuactglm/pull/127) | 2026-12-17 |

The comparisons the family rule keeps out of the package (`statmod`,
`glmnet`, `smurf`, freMTPL2) run in one Linux workflow of the package's own,
`compare.yaml`, calling `tools/compare/*.R`. Stage 2 creates it; Stages 3–5
and 8 each add a script.

## Stage 0 — Package identity

**Issue.** [#2](https://github.com/pedrobtz/zuactglm/issues/2), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** The package has its real identity, its symbol hygiene and the CI
it will be built under, before any engine code exists.

**Work.**

- `DESCRIPTION`: real Title and Description, `Authors@R` (`aut`, `cre`,
  `cph`), `Depends: R (>= 4.1)`, `Language: en-GB`, no `Imports`
  ([§3](design.md#3-position-in-the-zu-family)).
- `src/Makevars` and `src/Makevars.win`: hidden visibility,
  `$(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)`; `src/zuactglm.c` registers
  routines so `R_init_zuactglm` is the only exported symbol.
- `zuactglm_info()` reporting the BLAS and LAPACK in use and build flags
  (threads come in Stage 6).
- The condition helpers: `zuactglm_error` and its subclasses `_data`,
  `_size`, `_converge` ([§7](design.md#7-errors-and-messages)).
- Test runner: `tools/ci-run-tests.R`, shuffled with its seed printed,
  coverage on.
- CI: the `R-CMD-check` caller with the Windows R-devel runner row;
  `assurance.yml` with `ungated-jobs: fail`; the `full-ci`, `ci:minimal`
  and `ci:docs` labels.
- `.agents/assurance.md` from the template, kinds `compiled`, `spec`
  (GLM deviances and the penalised solver) and `emits` (tariff export);
  every row a `gap` naming the stage that fills it. The fuzz rows are
  `n/a: parses no bytes it did not produce`.
- Record in this roadmap anything tuned to keep the quick profile under
  five minutes.

**Tests.**

- Exported symbols: `nm` on the built shared object lists only
  `R_init_zuactglm`, in `tests/testthat/test-symbols.R`.
- Condition classes: each helper signals its class with
  `zuactglm_error` as parent, in `tests/testthat/test-conditions.R`.
- `zuactglm_info()`: names and types of its fields, and its BLAS entry
  equal to `extSoftVersion()["BLAS"]`/`La_library()`, in
  `tests/testthat/test-info.R`.

**Exit criteria.**

- A quick-profile pull request run is green and every check finishes in
  under five minutes.
- `assurance.yml` passes on the new `.agents/assurance.md`.
- Every **Tests.** line exists and was seen to fail (`test-symbols.R`
  with a deliberately exported function).

**Implementation notes (2026-12-11).** The current r-actions callers check
pull requests, scheduled main builds and manual dispatches. Main pushes
deploy the site. Write-token callers pin the commit for r-actions v1.56.0,
as required by the shared CI rules. On Windows, the symbol test reads the
PE export table with objdump; nm includes private symbols there.

The initial quick profile on PR #16 needed no tuning. The clang23 check took
4m22s, Ubuntu R-release 1m28s, native coverage 1m19s, R coverage 1m09s and
pkgdown 1m27s. Assurance and the changes gate took 7s each. The full profile
keeps all three compiler containers.

**Design.** [§3](design.md#3-position-in-the-zu-family),
[§7](design.md#7-errors-and-messages).

## Stage 1 — C accumulation core

**Issue.** [#3](https://github.com/pedrobtz/zuactglm/issues/3), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `full — first compiled code: PROTECT discipline, BLAS calls and the
core every later stage builds on, under valgrind, ASan and a dispatched
step-100 gctorture run`.

**Goal.** The outer step exists in C: given the coefficient vector and a
block of rows, it accumulates `X'WX` and `X'Wz` in fixed row blocks added in
block order, with factor columns kept as level indices, and it builds and
is tested without R.

**Work.**

- `src/core/zag_*.c`: the design encoding (linear columns, factor level
  indices, two-factor products) and the block accumulation, written
  against plain C headers only, `zag_` prefix
  ([§4.1](design.md#41-outer-and-inner-loop),
  [§4.3](design.md#43-streaming), [§4.4](design.md#44-determinism)).
  Accumulation in the level basis (one index per factor per row), loops
  over term pairs outside and rows inside. Block size a compile-time
  constant; blocks follow the global row index, so batch boundaries never
  change a sum. One thread; the block loop written so Stage 6 adds threads
  without changing results.
- Dense Hessian with the memory-budget cap (D13) ([§4.5](design.md#45-size-limits)),
  behind an internal accessor (column, diagonal, gradient update) so a
  later store can replace it.
- `src/zuactglm.c` glue: R vectors in, R-owned workspace out, no heap
  memory held across an R allocation.
- `ctest/`: a C driver building `src/core/` without R headers, on a fixed
  synthetic design; the harness for `alloc-failure` and `mutation`.
- Callers: `native-checks.yaml` (sanitizers, valgrind, rchk, analyzers),
  `gctorture.yaml` (wide step on push, step 100 on schedule and
  dispatch), `alloc-failure.yaml` and `mutation.yaml` on `ctest/`.
- `.agents/assurance.md`: the required-check rows these callers back.

**Tests.**

- `X'WX` and `X'Wz` for a mix of linear, factor and interaction columns:
  equal to `crossprod(model.matrix(...) * sqrt(w))` computed in R, to
  1e-12 relative, in `tests/testthat/test-accumulate.R`.
- Factor blocks never expanded: a 1 000-level factor accumulates with
  memory independent of the row count (allocation count from `ctest/`),
  in `ctest/test_accumulate.c`.
- Block-order summation: the same rows split into different batch
  boundaries give bit-identical sums (`identical()`), in
  `test-accumulate.R`.
- Allocation failure: every allocation in `src/core/` failed in turn
  leaves no leak and returns an error code, in `alloc-failure.yaml` on
  `ctest/`.

**Exit criteria.**

- Full-profile run green on the pull request, and a dispatched step-100
  gctorture run green on its last commit.
- `alloc-failure.yaml` green; `mutation.yaml` runs and its survivor list is
  recorded in the pull request.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§4.1](design.md#41-outer-and-inner-loop),
[§4.3](design.md#43-streaming), [§4.4](design.md#44-determinism),
[§4.5](design.md#45-size-limits).

## Stage 2 — Families and unpenalised IRLS

**Issue.** [#4](https://github.com/pedrobtz/zuactglm/issues/4), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** `act_fit()` fits unpenalised GLMs from a formula of terms on a
data frame or matrix, and matches `stats::glm()`.

**Work.**

- `act_fit()` with `family`, `offset`, `weights`, `data`; formula terms
  `t_linear()`, `t_nominal()`, `t_inter()`, `t_fixed()` with
  `penalty = "none"` ([§5.1](design.md#51-terms)).
- Families Poisson, gamma, binomial, Gaussian from `stats` objects, and
  `act_tweedie(power)` with a fixed power
  ([§6.1](design.md#61-families)).
- IRLS outer loop with line search on the deviance; non-convergence is
  `zuactglm_error_converge` (D12).
- Zero exposure or weight dropped and counted; `(missing)` factor level;
  `na = "level"` for numerics; most-exposed base level and `base =`
  ([§6.2](design.md#62-offsets-and-weights),
  [§6.3](design.md#63-base-levels), [§6.7](design.md#67-missing-values)).
- The `max_coef` limit, refused with `zuactglm_error_size` before any
  allocation ([§4.5](design.md#45-size-limits)).
- `predict(fit, newdata, type = "link" | "response")`.
- `compare.yaml` and `tools/compare/glm.R`: Tweedie against `statmod`.
- `.agents/assurance.md`: the GLM-fit boundary row and the `max_coef`
  limit row.

**Tests.**

- Unpenalised fits on Poisson, gamma, binomial and Gaussian with offsets
  and weights: coefficients equal `stats::glm()` to 1e-8 relative, in
  `tests/testthat/test-fit-glm.R`.
- Tweedie with fixed power: equal to `glm(family = statmod::tweedie())`
  to 1e-8, in `tools/compare/glm.R`.
- Dropped rows: counts in the fit equal the zero-exposure and zero-weight
  rows; the fit equals `glm()` on the filtered data, in
  `test-fit-glm.R`.
- Missing values: a factor `NA` becomes `(missing)` and the fit equals
  `glm()` with that level made explicit; a numeric `NA` without
  `na = "level"` is `zuactglm_error_data`, in
  `tests/testthat/test-missing.R`.
- Base level: the most-exposed level has relativity 1 unless `base =`;
  equals `glm()` after `relevel()`, in `test-fit-glm.R`.
- `max_coef`: `max_coef - 1` and `max_coef` coefficients fit;
  `max_coef + 1` is `zuactglm_error_size` with no allocation, in
  `tests/testthat/test-limits.R`.
- Non-convergence: a separable binomial with `maxit = 2` is
  `zuactglm_error_converge`, in `test-fit-glm.R`.
- `predict()`: equals `predict.glm()` on both scales for new data with an
  unseen factor level refused, in `tests/testthat/test-predict.R`.

**Exit criteria.**

- Quick-profile run green; `compare.yaml` green.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§5.1](design.md#51-terms), [§5.2](design.md#52-fitting-and-selection),
[§6.1](design.md#61-families)–[§6.3](design.md#63-base-levels),
[§6.7](design.md#67-missing-values), [§7](design.md#7-errors-and-messages).

## Stage 3 — Penalised inner solver

**Issue.** [#5](https://github.com/pedrobtz/zuactglm/issues/5), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** The inner step minimises the quadratic approximation plus
per-coordinate lasso and ridge under box bounds, and every fit checks its
own KKT conditions.

**Work.**

- Bounded coordinate descent in `src/core/` on the K × K system, with
  per-coordinate lasso weight, ridge weight and bounds (D4,
  [§4.2](design.md#42-one-penalty-engine)).
- `penalty =` and `weight =` on `t_linear()`, `t_nominal()`, `t_inter()`;
  a single `lambda` value; sign bounds on linear terms.
- The KKT check, run on every fit and stored in it
  ([§9](design.md#9-testing) Optimality).
- `tools/compare/glmnet.R`: one λ on linear terms against `glmnet`.

**Tests.**

- KKT on every test fit: each coordinate's gradient lies in the
  penalty's subdifferential respecting bounds, to 1e-8, in
  `tests/testthat/test-kkt.R` and asserted by a helper every fit test
  calls (`tests/testthat/helper-kkt.R`).
- Inner problem: coefficients equal to the brute-force oracle (D16), to
  1e-9, with the zero and bound pattern identical, on small subproblems
  (split-coded factor, rare level, box and sign bounds), in
  `tests/testthat/test-inner.R` with the oracle in
  `tests/testthat/helper-inner-oracle.R`.
- Penalty off reproduces Stage 2: `penalty = "none"` and λ = 0 give the
  `glm()` coefficients, in `test-fit-glm.R`.
- One λ on Gaussian and Poisson linear terms: equal to `glmnet` at the
  same λ to 1e-6, in `tools/compare/glmnet.R`.
- Bounds: a sign-bounded coefficient whose unconstrained optimum is
  negative sits at 0 with KKT satisfied, in `test-kkt.R`.

**Exit criteria.**

- Quick-profile run green; `compare.yaml` green.
- `.agents/assurance.md`: the inner-problem boundary row.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§4.1](design.md#41-outer-and-inner-loop),
[§4.2](design.md#42-one-penalty-engine), [§9](design.md#9-testing).

## Stage 4 — Fused and spline terms

**Issue.** [#6](https://github.com/pedrobtz/zuactglm/issues/6), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** Ordered factors fuse adjacent levels, numeric variables take
P-splines, both can be monotone, and `act_groups()` tells merges from
constraint ties.

**Work.**

- `t_fused(f, monotone =)` by split coding onto the inner solver;
  `t_spline(x, df =, monotone =)` with B-spline basis and second-difference
  ridge ([§4.2](design.md#42-one-penalty-engine),
  [§6.6](design.md#66-constraints)).
- Penalty weights as §6.4 defines them (D10), computed once on the full data and
  held fixed across folds
  ([§6.4](design.md#64-penalty-scaling)).
- `act_groups(fit)`: merged levels per term, lasso merges shown apart
  from constraint ties.
- `tools/compare/smurf.R`: the multi-type lasso paper's setting against
  `smurf`.

**Tests.**

- Fusion: on the paper's setting, merged groups equal `smurf`'s at
  matched λ, in `tools/compare/smurf.R`.
- Split coding: with penalty off, `t_fused()` coefficients map to the
  same fitted values as `glm()` on the factor, in
  `tests/testthat/test-fused.R`.
- Monotone: relativities are monotone and KKT holds with the bounds
  active; a constraint-tied pair is reported as such by `act_groups()`,
  in `test-fused.R` and `tests/testthat/test-spline.R`.
- Spline: with penalty off, fitted values equal `glm()` on the same
  `splines::splineDesign()` basis, in `test-spline.R`.
- Penalty scaling: the per-coordinate weights equal §6.4's definition on
  a hand-computed example, in `tests/testthat/test-scaling.R`.

**Exit criteria.**

- Quick-profile run green; `compare.yaml` green.
- `.agents/assurance.md`: the fusion boundary row.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§4.2](design.md#42-one-penalty-engine),
[§6.4](design.md#64-penalty-scaling), [§6.6](design.md#66-constraints).

## Stage 5 — Path, grouped CV and refit

**Issue.** [#7](https://github.com/pedrobtz/zuactglm/issues/7), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** A fit runs a λ path with warm starts, selects λ by grouped
cross-validation, and `act_refit()` publishes unshrunk relativities on the
selected structure.

**Work.**

- λ path from λ_max down a log grid, warm starts; `act_path()`.
- `act_folds(group, k)` from a hash of the group key; `lambda = "cv"`,
  `rule = "1se"`.
- `act_refit()`: structure fixed, penalty off, standard errors (D5).
- Tweedie power by profile likelihood when `power = NULL`, grid and
  choice stored (D9, [§6.1](design.md#61-families)).
- `tools/compare/glmnet.R` extended to the whole path.

**Tests.**

- λ_max: every penalised coefficient is zero at λ_max and one is not just
  below it, in `tests/testthat/test-path.R`.
- Path: on linear terms, coefficients along the path equal `glmnet`'s to
  1e-6, in `tools/compare/glmnet.R`.
- Folds: all rows of a group share a fold; fold assignment is unchanged
  by row order and is a pure function of the key (fixed expected folds for
  fixed keys), in `tests/testthat/test-folds.R`.
- CV selection: the chosen λ equals the arg-min (or 1-SE) of the stored
  out-of-fold deviance, recomputed in R from per-fold fits, in
  `tests/testthat/test-cv.R`.
- Refit: coefficients and standard errors equal `glm()` on the design
  with merged levels collapsed and dropped terms removed, in
  `tests/testthat/test-refit.R`.
- Tweedie power: the chosen power is the grid's maximum of the profile
  log-likelihood computed independently in R, in `test-path.R`.

**Exit criteria.**

- Quick-profile run green; `compare.yaml` green.
- `.agents/assurance.md`: the lasso-path boundary row.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§5.2](design.md#52-fitting-and-selection),
[§6.5](design.md#65-selection-and-refit), [§6.1](design.md#61-families).

## Stage 6 — Streaming and threads

**Issue.** [#8](https://github.com/pedrobtz/zuactglm/issues/8), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `full — worker threads in C next to the R API: threadcheck, ASan
and valgrind before the pricing stages build on the engine`.

**Goal.** A fit takes a function yielding batches (Arrow record batches
through `zuarrow`) as well as in-memory data through the same code path,
and results are bit-identical across thread counts and between the two.

**Work.**

- Batch source in `act_fit(data = <function>)`; in-memory data run as
  slices through the same path (D6, [§4.3](design.md#43-streaming)).
- `zuarrow` record batches in `Suggests`, guarded. While zuarrow has no
  CRAN release, `Remotes: pedrobtz/zuarrow` points CI's installers at GitHub
  (removed at v0.1.0 readiness, which checks zuarrow as released).
- OpenMP threads with the macOS `configure` probe (D14), blocks summed in
  block order, never a `reduction(+:)` or atomics (D7, [§4.4](design.md#44-determinism));
  `threads =` argument and option, `OMP_THREAD_LIMIT` respected, at most 2
  under `_R_CHECK_LIMIT_CORES_`, one thread in forked children; threads
  capped by the memory budget (D13); OpenMP availability and thread counts
  in `zuactglm_info()`.
- No BLAS or LAPACK call inside the threaded outer step.
- `threadcheck.yml` caller.
- `.agents/assurance.md`: the streaming boundary row.

**Tests.**

- Streamed against in-memory: bit-identical coefficients (`identical()`)
  at 1, 2 and 8 threads and for three batch sizes, in
  `tests/testthat/test-stream.R`.
- Thread limits: `_R_CHECK_LIMIT_CORES_` caps at 2 and a forked child runs
  one thread, read back from the fit, in `tests/testthat/test-threads.R`.
- `zuarrow` batches: the same fit as the data frame they came from,
  `identical()`, skipped without `zuarrow`, in `test-stream.R`.
- Invariance: permuting rows, relabelling factor levels and rescaling a
  linear variable change nothing that should not change (to 1e-10;
  relabelling exactly), in `tests/testthat/test-invariance.R`.
- No R API from workers: `threadcheck.yml` green.
- A batch function that errors mid-stream: the error reaches the caller
  with its class and no partial fit is returned, in `test-stream.R`.

**Exit criteria.**

- Full-profile run green on the pull request, `threadcheck.yml` green,
  and `nosuggests` green without `zuarrow`.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§4.3](design.md#43-streaming), [§4.4](design.md#44-determinism).

## Stage 7 — Pricing outputs and tariff export

**Issue.** [#9](https://github.com/pedrobtz/zuactglm/issues/9), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** A fitted model gives everything a tariff review needs and
exports it for a rating engine.

**Work.**

- `act_relativities()` (relativity, group, s.e. and refit interval, D15;
  levels merged with the base flagged rather than given a zero-width
  interval),
  `predict(type = "relativity")`, `act_lift()`, `act_gini()`,
  `act_compare()` ([§5.3](design.md#53-pricing-outputs)).
- `act_tariff(fit, path)`: CSV tables and the JSON document with
  provenance and the coefficient hash ([§6.8](design.md#68-tariff-export)).
- `zujson` in `Suggests` as the JSON reader for the round trip.
- `.agents/assurance.md`: the two tariff boundary rows.

**Tests.**

- Relativities: `exp()` of refit coefficients against the base, merged
  levels sharing one value, in `tests/testthat/test-relativities.R`.
- Lift and Gini: equal to hand-computed values on a small example and to
  a direct R implementation of the formulas on random data, in
  `tests/testthat/test-lift.R`.
- `act_compare()`: identical models report no change; a moved level is
  reported with its old and new relativity, in
  `tests/testthat/test-compare.R`.
- CSV round trip: `utils::read.csv()` of every table gives back the
  relativities exactly (hex-exact numbers), in
  `tests/testthat/test-tariff.R`.
- JSON round trip: `zujson` reads the document back to the same tables,
  formula, λ, row count and exposure; the hash equals the hash recomputed
  from the coefficients, skipped without `zujson`, in `test-tariff.R`.
- Pricing from the export: rates computed from the exported tables alone
  equal `predict(type = "response")`, in `test-tariff.R`.

**Exit criteria.**

- Quick-profile run green.
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Design.** [§5.3](design.md#53-pricing-outputs),
[§6.8](design.md#68-tariff-export).

## Stage 8 — Case study, benchmarks and vignette

**Issue.** [#10](https://github.com/pedrobtz/zuactglm/issues/10), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** The README case study runs end to end on freMTPL2, the §8
targets are measured, and the Get started vignette is evaluated.

**Work.**

- README case study ([§11](design.md#11-example-the-case-study-in-the-readme)),
  freMTPL2 downloaded at the pinned commit (D17), never shipped.
- The synthetic stand-in (§9 Data) for examples and the vignette.
- `tools/bench/` and a dispatch-only Linux job in `compare.yaml` measuring
  the §8 targets; results recorded in the design.
- `vignettes/zuactglm.Rmd` switched to `eval = TRUE` on the synthetic
  stand-in, output checked.
- `tools/compare/fremtpl2.R`: the case study's frequency model against
  `glm()` with hand bands.

**Tests.**

- Case study: the frequency fit's KKT holds and its unpenalised refit
  equals `glm()` on the selected grouping, in `tools/compare/fremtpl2.R`.
- Benchmarks: the first two §8 targets met on the Linux runner, scaled to
  its core count, in the dispatch job.
- Vignette: knitted by `R CMD check` with its chunks evaluated.

**Exit criteria.**

- Quick-profile run green; the dispatch benchmark job green with numbers
  recorded in [§8](design.md#8-performance-targets).
- Every **Tests.** line exists, compares against its oracle, and was seen
  to fail.

**Deviation (2026-12-16).** The dispatched benchmark job is red: on the
4-core runner the 50-λ path took 134.9 s against a scaled target of 20 s,
and 5-fold CV 728.3 s against 120 s
([run 49765980822](https://github.com/pedrobtz/zuactglm/actions/runs/49765980822)).
The numbers are in [§8](design.md#8-performance-targets); the targets are
not weakened, and [#39](https://github.com/pedrobtz/zuactglm/issues/39)
tracks the work, most of which is R-level work per IRLS step that threads
cannot divide. The case study also found five engine defects: three fixed
here with tests (#34, #35, #38), two left open and fixed after the stage
(#36, D25; #37, D26, which also removed the case study's
`inner_maxit = 10000L`).

**Resolved (2026-12-16) by #39 ([#45](https://github.com/pedrobtz/zuactglm/pull/45)).** The dispatched benchmark job is green:
the 50-λ path took 10.6 s against 20 s and 5-fold CV 49.9 s against 120 s
([run 49807646860](https://github.com/pedrobtz/zuactglm/actions/runs/49807646860)).
The changes are recorded in D27 and the numbers in
[§8](design.md#8-performance-targets), next to the first measurement.

**Design.** [§8](design.md#8-performance-targets),
[§11](design.md#11-example-the-case-study-in-the-readme),
[§12](design.md#12-acceptance-criteria-for-v010).

## Stage 9 — Assurance

**Issue.** [#11](https://github.com/pedrobtz/zuactglm/issues/11), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `quick`.

**Goal.** The package meets the shared assurance rules for `compiled`,
`spec` and `emits`.

**Work.**

- Every required check wired: `alloc-failure` and `mutation` on a
  schedule over `ctest/`; fuzz rows `n/a` with their reason.
- Every row of `.agents/assurance.md` filled.
- Mutation survivors and native-coverage gaps read; those missing oracles
  filed as issues.

**Tests.**

- Each survivor or gap that hides a missing oracle gets its test, or an
  issue moved under "After 0.1.0" with a reason.

**Exit criteria.**

- `assurance.yml` green.
- Every remaining `gap #<issue>` closed or moved under "After 0.1.0" with a
  reason.

**Design.** [§9](design.md#9-testing).

**Done (2026-12-16).** Also closed #44: the C suite failed on main, so
mutation tested nothing and alloc-failure was red. Deviations, dated
2026-12-16:

- The alloc-failure sweep runs the C driver alone. The reusable
  workflow counts allocations per process and starts the run through
  `sh -c`, so a startup floor in the driver keeps the shell's
  allocations below the first swept position
  ([r-actions#161](https://github.com/pedrobtz/r-actions/issues/161)).
- The mutation caller runs the built driver once, unmutated, in its
  `build` step, because mull-runner's failed warm-up does not fail the
  reusable workflow
  ([r-actions#135](https://github.com/pedrobtz/r-actions/issues/135)).
- Of the 42 Mull survivors left, none hides a missing oracle. Each is
  equivalent at an equality, a write to a cell nothing reads, one past a
  stack buffer that only a sanitizer sees, or a per-thread scratch offset
  that only concurrent threads could expose.
- #49 (fits pass no memory budget, so D13's thread cap never applies in
  `act_fit()`) is a behaviour question, not an assurance gap. Settled
  2026-12-16: D13 is amended so that `max_coef` alone refuses; see
  "After 0.1.0".

## Stage 10 — Full CI

**Issue.** [#12](https://github.com/pedrobtz/zuactglm/issues/12), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `full`.

**Goal.** The default branch's code passes the whole r-actions profile.

**Work.**

- Run the full profile (`full-ci` label) and fix everything it finds:
  valgrind, ASan, every platform leg, `nosuggests`, `nold`,
  cran-special.
- Dispatch gctorture at step 100 on the branch and fix what it finds, with
  any open `gctorture` issue the scheduled run filed.

**Tests.**

- Each fix carries a test that failed before it.

**Exit criteria.**

- A full-profile run green on the pull request, a dispatched one green on
  the merge commit, and a dispatched step-100 gctorture run green on the
  pull request's last commit.

**Design.** [§12](design.md#12-acceptance-criteria-for-v010).

## Stage 11 — v0.1.0 readiness

**Issue.** [#13](https://github.com/pedrobtz/zuactglm/issues/13), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `full`.

**Goal.** The package is versioned and documented as 0.1.0.

**Work.**

- `Version: 0.1.0` and the matching `NEWS.md` heading.
- `cran-comments.md` listing the r-actions CI legs as test environments.
- `urlchecker::url_check()` and `spelling::spell_check_package()` clean.
- Any `Remotes:` removed; `zuarrow` and `zujson` checked as released.

**Deviation (2026-12-16).** zuarrow is on r-universe only; `Remotes` replaced
by `Additional_repositories: https://pedrobtz.r-universe.dev`. CRAN submission
waits on zuarrow reaching CRAN or keeps it optional. Every use of zuarrow is
conditional, so the package checks without it. pak, which the CI installers use,
ignores `Additional_repositories`, so a repository-level `.Rprofile`
(build-ignored) adds r-universe to `repos`. zujson 0.1.1 is on CRAN.

**Tests.**

- None new; the suite and the full profile.

**Exit criteria.**

- A full-profile r-actions run green on the merge commit.

**Design.** [§12](design.md#12-acceptance-criteria-for-v010).

## Stage 12 — Review

**Issue.** [#14](https://github.com/pedrobtz/zuactglm/issues/14), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuactglm/issues/1).

**CI.** `full`.

**Goal.** The release candidate has been reviewed twice and every
blocking finding fixed.

**Work.**

1. Critical review (`pkg-critical-review`): blocking and required
   findings become sub-issues of this stage's issue, fixed together in one
   pull request.
2. CRAN review (`pkg-cran-review`), after those fixes.

**Tests.**

- Each finding's fix carries a test that failed before it.

**Exit criteria.**

- Every blocking and required review issue closed.
- The `pkg-cran-review` table clean; `NEWS.md` reflects any user-visible
  fix.
- A full-profile run green on the default branch, whose head becomes the
  release commit.

**Design.** [§12](design.md#12-acceptance-criteria-for-v010).

**Progress (2026-12-17).** The critical review's fixes merged in
[#125](https://github.com/pedrobtz/zuactglm/pull/125). The CRAN review
([#127](https://github.com/pedrobtz/zuactglm/pull/127)) added an example to
every exported function, rewrote `Description` with its method references,
cleared the spelling check, put the r-universe install first in the README
and named the CI legs in `cran-comments.md`. Deviation, dated 2026-12-17:

- The CRAN review is not clean, so #14 stays open. With the incoming
  remote checks on, `R CMD check --as-cran` adds a second NOTE besides
  "New submission": zuarrow, in `Suggests`, is not in a mainstream
  repository ([#126](https://github.com/pedrobtz/zuactglm/issues/126)).
  CRAN's pretest does not read `cran-comments.md`, so the CRAN upload
  waits on zuarrow reaching CRAN or on dropping it from `Suggests`. The
  r-universe release does not wait.
- No finding changed behaviour, so no new test and no `NEWS.md` entry.

## After 0.1.0

- [§14](design.md#14-later-versions-in-the-order-they-are-expected): every
  item (nominal fusion, random effects, interaction search, double GLMs,
  joint frequency and severity, Excel), as the design already defers them.
- `zutable` input ([§3](design.md#3-position-in-the-zu-family), D18): waits
  for a `zutable` release.
- A single memory budget for fits ([D13](design.md#13-decisions), #49): needs
  the R-side K × K copies moved into C, as they are most of the peak.
- `zuqp` as a second inner-problem oracle ([§9](design.md#9-testing)):
  waits for a `zuqp` release.

## Blocking open questions

None. Q1–Q6, the inner-problem oracle and the threading mechanism were
settled on 2026-12-11 (design D10, D13–D18).
