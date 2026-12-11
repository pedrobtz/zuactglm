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
| alloc-failure | done | alloc-failure.yaml (weekly sweep over `ctest/zag_ctest`, build shared with the baseline) |
| mutation | done | mutation.yaml (weekly Mull over `src/core/` against `ctest/zag_ctest`; survivors recorded in the stage pull request) |
| fuzz | n/a: parses no bytes it did not produce | n/a: no input parser |
| fuzz-reach | n/a: parses no bytes it did not produce | n/a: no input parser |

## Boundaries

| Boundary | Oracle | Carried by |
| --- | --- | --- |
| C block accumulation | Weighted cross-products of an R model matrix | tests/testthat/test-accumulate.R; ctest/test_accumulate.c |
| GLM coefficients and deviances | stats::glm and statmod's Tweedie family | tests/testthat/test-fit-glm.R, test-missing.R, test-predict.R; tools/compare/glm.R |
| Penalised quadratic subproblem | Enumerate feasible sign and bound patterns, solve each in R and minimise the objective | tests/testthat/test-inner.R with helper-inner-oracle.R; test-kkt.R with helper-kkt.R |
| Ordered factor fusion | smurf's merge path along the λ grid, identical grouping sequence | tools/compare/smurf.R; tests/testthat/test-fused.R (split coding vs glm, monotone KKT, act_groups tie types); test-scaling.R (§6.4 weights) |
| Lasso path | glmnet on the same design, whole path at matched λ | tools/compare/glmnet.R; tests/testthat/test-path.R (λ_max vs independent null-fit gradient), test-cv.R (stored CV recomputed from per-fold fits), test-folds.R, test-refit.R |
| Streamed fits | In-memory coefficients at different batch sizes and thread counts | gap #8 (Stage 6) |
| CSV tariff | utils::read.csv and response predictions from the exported rates | gap #9 (Stage 7) |
| JSON tariff | zujson reads the tables and provenance, with a coefficient hash recomputed independently | gap #9 (Stage 7) |

## Limits

| Limit | Unit | Straddled by |
| --- | --- | --- |
| Dense Hessian workspace budget | bytes | tests/testthat/test-accumulate.R (budget straddled one below/at/above); ctest/test_accumulate.c (SIZE_MAX edges) |
| Maximum fitted coefficient count | coefficients after removing empty levels and fixed terms | tests/testthat/test-limits.R (max_coef - 1 / + 1 straddled) |
| Worker count | threads | gap #8 (Stage 6) |
