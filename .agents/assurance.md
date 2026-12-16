# Assurance

Checks and independent oracles for the v0.1.0 roadmap. Each gap refers to the
stage issue that supplies its test or workflow.

## Kinds

`compiled` `spec` `emits`

## Required checks

| Check | Status | Where |
| --- | --- | --- |
| sanitizers | done | native-checks.yaml |
| valgrind | done | native-checks.yaml |
| rchk | done | native-checks.yaml |
| gctorture | done | gctorture.yaml |
| analyzers | done | native-checks.yaml |
| alloc-failure | done | alloc-failure.yaml (weekly sweep over `ctest/zag_ctest` alone, built by the baseline: each of its 26 allocations is a core workspace, and each failed one must return ZAG_MEMORY with no workspace; 26 of 26 reached the target on 2026-12-16, #44) |
| mutation | done | mutation.yaml (weekly Mull over `src/core/` against `ctest/zag_ctest`, which runs once unmutated first so a red suite fails the job, #44; 2026-12-16: 397 killed, 42 survived, each read in the Stage 9 pull request: equivalent at an equality, a write to a cell never read, one past a stack buffer that only a sanitizer sees, or per-thread scratch offsets that only concurrent threads could expose) |
| fuzz | n/a: parses no bytes it did not produce: input is R data frames, or batches zuarrow has already decoded, and the tariff files are written, never read | n/a: no input parser |
| fuzz-reach | n/a: parses no bytes it did not produce (see fuzz) | n/a: no input parser |

## Boundaries

| Boundary | Oracle | Carried by |
| --- | --- | --- |
| C block accumulation | Weighted cross-products of an R model matrix; in C, X'WX and X'Wz written out from the design matrix | tests/testthat/test-accumulate.R (#39: block terms on both sides of a factor with base rows and of linear terms; identical across threads 1–8 and batch cuts; block sums added in block order at any thread count and batch start); ctest/test_accumulate.c (exact on a linear, width-3 block, factor, block and linear design and on a 3 × 2 interaction; identical at 1, 2, 3 and 5 threads and four batch cuts, and equal to the written-out sums, with runs split inside a block; each non-finite or negative weight, non-finite value and out-of-range code refused with the earlier batches untouched; the workspace poisoned and guarded, #44); tests/testthat/test-glue.R (every native argument refusal by class) |
| C linear predictor | The R computation in the same term order, identical(); the model-matrix product | tests/testthat/test-eta.R (#39: identical at threads 1–8, without fixed terms and on zero rows; interaction cells; codes outside a term and malformed input refused); ctest/test_accumulate.c (base + X beta written out, exact, for block, factor and both interaction shapes, across three blocks, with a guard past the output) |
| Batch windows over encoded columns | The batch-list accumulation on the same cuts, identical() | tests/testthat/test-eta.R (#39: batch sizes 1 to 10⁶ either side of the 1024-row block, 3 threads, the budget straddle, refusals) |
| C Poisson and Gamma IRLS quantities | The families' own R functions, identical(); whole fits through the R functions | tests/testthat/test-family-c.R (#39: means, deviance residuals, working weights and responses at 1 and 3 threads, with underflowing and large eta and zero responses; only stats' log-link Poisson and Gamma recognised; single-λ, path and Gamma fits identical() to fits through the R functions; refusals) |
| C products of the IRLS step | R's %*% | tests/testthat/test-products.R (#39: t(M) H M exactly symmetric and t(M) g for a block map and a dense one, M x, the empty case, refusals) |
| Warm-started IRLS | Cold single-λ fits at each λ; KKT | tests/testthat/test-warm.R (#39: a start at the solution takes one step; a start with non-finite deviance equals the cold fit; every path column and the CV refit equal cold single-λ fits, with KKT) |
| GLM coefficients and deviances | stats::glm and statmod's Tweedie family | tests/testthat/test-fit-glm.R (including an integer linear column, #34), test-missing.R, test-predict.R; test-converge.R (an aliased design, which glm() aliases, refused as not positive definite); tools/compare/glm.R |
| Penalised quadratic subproblem | Enumerate feasible sign and bound patterns, solve each with the coordinates at a bound moved to the right-hand side, and minimise the objective; the KKT residual written as a distance to an interval | tests/testthat/test-inner.R with helper-inner-oracle.R (a case with two non-zero bounds binding, which the helper failed before it carried the bound values, Stage 9); test-kkt.R with helper-kkt.R; test-converge.R (#37: the converged solve equals the oracle, a warm start at the solution stops after one sweep); ctest/test_cd.c (the same oracle in C on eight problems with zero and non-zero bounds, lasso and ridge; the returned residual equal to the interval form after every solve and at no-sweep points) |
| Ordered factor fusion | smurf's merge path along the λ grid, identical grouping sequence | tools/compare/smurf.R; tests/testthat/test-fused.R (split coding vs glm, monotone KKT, act_groups tie types); test-scaling.R (§6.4 weights) |
| Lasso path | glmnet on the same design, whole path at matched λ | tools/compare/glmnet.R; tests/testthat/test-path.R (λ_max vs independent null-fit gradient, in the δ basis for fused terms via tail sums (#35); path and CV fits of a fused term vs single-λ fits (#35)), test-cv.R (stored CV recomputed from per-fold fits), test-folds.R, test-refit.R (a term dropped ahead of a merged one, refit vs glm, #38) |
| Case study on freMTPL2 | KKT recomputed from the stored inner system; stats::glm on the selected grouping and on the hand bands | tools/compare/fremtpl2.R (stops on a KKT violation above 1e-6, a refit or hand-band deviance off by 1e-8 relative or a link off by 1e-6) |
| Empty factor levels | stats::glm on the factor with each empty level joined as D25 says; the same fit on the data without the empty levels; KKT | tests/testthat/test-empty-levels.R (#36: fused join rule on ties, runs and ends; penalised fits identical() to the fit without the empty levels, with KKT; nominal levels and interaction cells at the base; refusals; streamed fit, refit and tariff files identical to in-memory; tariff rows price an empty level as its joined level; CV per-fold deviances equal fits on each fold with the fold-local join) |
| Missing factor values | stats::glm on the factor in declared order plus a `(missing)` level; the penalised deviance of D28 written by hand (bands chained in declared order, γ an edge to the base, weights from exposure shares), raised by every ±h step; KKT; per-fold fits on the training rows | tests/testthat/test-missing.R (#41: the issue's reproduction, declared order, unused level in `empty_levels` and priced; nominal and interaction order vs glm; default base never `(missing)`, fused `base = "(missing)"` refused; γ's weight; γ free of the monotone bound; γ = 0 puts `(missing)` in the base's group through refit vs glm, relativities and tariff; NA refused by predict() of a fit without one; an all-dropped `(missing)` joins the base, identical() to the fit without it; streamed fit, refit and tariff files identical to in-memory; a CV fold without NA pins γ = 0) |
| Fixed terms | stats::glm with the offset `log(relativities)`; the same model with the fixed relativities moved into `offset =` | tests/testthat/test-fixed.R (#43: the issue's reproduction; Poisson with exposure, Gamma and gaussian vs glm; streamed identical(); §6.4 weights, λ_max (and an independent null-fit gradient), path, CV and refit with its SEs equal to the offset model; Tweedie profile log-likelihoods equal; the tariff refusal; relativities refused unless positive, finite and naming every level); #46: predict() in all types equals glm()'s linear predictor less the exposure offset, `act_lift()` predicted total equals the observed total (score equations), streamed identical() (D29) |
| Synthetic stand-in `policies` | The relativities the generating script simulated from | tests/testthat/test-policies.R (shipped data identical to `make_policies()`; CV fit keeps every true band boundary, age relativities within 25 %, region effects, bonus-malus slope and vehicle-age curve within 20 % of the truth) |
| Streamed fits | In-memory coefficients at different batch sizes and thread counts | tests/testthat/test-stream.R (batch function bit-identical to in-memory and to zuarrow batches; bit-identical across threads 1/2/8 and batch sizes 50/137/4096; mid-stream bad batch refused); test-refit.R (#30: streamed refit identical() to the in-memory refit, act_tariff() files byte-identical, a source that cannot be read again refused; refit predict() on raw data vs glm() on the collapsed factors); test-invariance.R (row permutation, level relabel, 1e-10 rescale) |
| CSV tariff | utils::read.csv and response predictions from the exported rates | tests/testthat/test-tariff.R (#12: every number's text is its `%.17g` decimal, and zujson's correctly rounded reader gives every table back hex-exact on all platforms; `read.csv` identical() where `.Machine$longdouble.digits` is 64, within one ulp elsewhere, the helper's verdict checked against R's parser on 10 003 seeded doubles; pricing from the exported tables alone equals predict(type = "response") on the refit) |
| JSON tariff | zujson reads the tables and provenance, with a coefficient hash recomputed independently | tests/testthat/test-tariff.R (zujson round trip of tables, formula, λ, row count, relativities, base rate and coefficients identical() (#12), exposure from the offset; FNV-1a-64 hash checked on published FNV test vectors and recomputed from the coefficient bytes by an independent reference; skipped without zujson) |

## Limits

| Limit | Unit | Straddled by |
| --- | --- | --- |
| Dense Hessian workspace budget | bytes | tests/testthat/test-accumulate.R (budget straddled one below/at/above); ctest/test_accumulate.c (SIZE_MAX edges; 79, 80 and 81 bytes at 2 columns) |
| Threads the budget allows (D13) | bytes of workspace per thread count | ctest/test_accumulate.c (a budget at a thread count's workspace keeps it, one byte under drops one thread, one over keeps it, at 2 to 4 threads; one thread whenever the dense Hessian fits); tests/testthat/test-glue.R (the same from R, the result unchanged) |
| Workspace size | doubles, at ZAG_SCRATCH ± 1 coefficients | ctest/test_accumulate.c (the request equals the layout zag_accumulate.h documents at 1, 2, 124, 1000, 2047, 2048 and 2049 coefficients and 1 to 3 threads; 66 656 bytes of scratch per thread at 124, as design §4.5 says; it does not grow with the rows, #44) |
| Native thread clamp | threads, 1 to ZAG_MAX_THREADS = 64 | ctest/test_accumulate.c (0, 1, 2, 63, 64, 65 and UINT_MAX asked) |
| Native column cap | columns, 10⁶ | tests/testthat/test-glue.R (999 999 and 10⁶ reach the budget, 10⁶ + 1 is refused by the layout) |
| Accumulation block | rows, ZAG_BLOCK_ROWS = 1024 | tests/testthat/test-accumulate.R (batch sizes 1000, 1024, 1025, cuts at 1023 and 1024); ctest/test_accumulate.c (cuts at 1000, 1023, 1024 and 3072) |
| Level codes | codes, 0 to the term's level count | ctest/test_accumulate.c (a code equal to the width accepted, one above it and −1 refused, for factors and both interaction indices, in zag_add and zag_eta) |
| Maximum fitted coefficient count | coefficients after removing empty levels and fixed terms | tests/testthat/test-limits.R (max_coef - 1 / + 1 straddled; with empty levels removed, #36) |
| Inner coordinate-descent sweeps | sweeps per inner step (`inner_maxit`) | tests/testthat/test-converge.R (#37: the sweeps a solve needs, one below errors, at and one above converge; `inner_maxit = 1` errors on single λ, path, CV and an unpenalised monotone fit) |
| Outer IRLS iterations | IRLS iterations (`maxit`), intercept-only fit | tests/testthat/test-converge.R (#37: intercept-only fit at `maxit = 1` errors, converged one equals the closed form; a line search with no descent step errors); test-fit-glm.R |
| Worker count | threads | tests/testthat/test-threads.R (argument validated; capped by OpenMP maximum, OMP_THREAD_LIMIT, _R_CHECK_LIMIT_CORES_; zuactglm.threads option; forked child resolves to 1; fit$threads read back) |
| Lift groups `g` | groups, 2 to nrow(data) | tests/testthat/test-limits.R (1 and nrow + 1 refused; 2, 3, nrow − 1 and nrow give that many groups of ⌊n/g⌋ or ⌈n/g⌉ rows) |
| CV folds `k` | folds, at least 2 | tests/testthat/test-limits.R (1 refused; 2 and 3 give that many folds) |
| Spline basis `df` | basis columns, at least 4 | tests/testthat/test-limits.R (3 refused; 4 and 5 fit, one coefficient apart) |
