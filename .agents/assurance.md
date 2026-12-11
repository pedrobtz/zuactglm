# Assurance

Checks and independent oracles for the v0.1.0 roadmap. Each gap refers to the
stage issue that supplies its test or workflow.

## Kinds

`compiled` `spec` `emits`

## Required checks

| Check | Status | Where |
| --- | --- | --- |
| sanitizers | gap #3 | Stage 1, native-checks.yaml |
| valgrind | gap #3 | Stage 1, native-checks.yaml |
| rchk | gap #3 | Stage 1, native-checks.yaml |
| gctorture | gap #3 | Stage 1, gctorture.yaml |
| analyzers | gap #3 | Stage 1, native-checks.yaml |
| alloc-failure | gap #3 | Stage 1, alloc-failure.yaml |
| mutation | gap #3 | Stage 1, mutation.yaml |
| fuzz | n/a: parses no bytes it did not produce | n/a: no input parser |
| fuzz-reach | n/a: parses no bytes it did not produce | n/a: no input parser |

## Boundaries

| Boundary | Oracle | Carried by |
| --- | --- | --- |
| C block accumulation | Weighted cross-products of an R model matrix | gap #3 (Stage 1) |
| GLM coefficients and deviances | stats::glm and statmod's Tweedie family | gap #4 (Stage 2) |
| Penalised quadratic subproblem | Enumerate feasible sign and bound patterns, solve each in R and minimise the objective | gap #5 (Stage 3) |
| Ordered factor fusion | smurf's groups at matched penalty | gap #6 (Stage 4) |
| Lasso path | glmnet on the same linear design and penalty path | gap #7 (Stage 5) |
| Streamed fits | In-memory coefficients at different batch sizes and thread counts | gap #8 (Stage 6) |
| CSV tariff | utils::read.csv and response predictions from the exported rates | gap #9 (Stage 7) |
| JSON tariff | zujson reads the tables and provenance, with a coefficient hash recomputed independently | gap #9 (Stage 7) |

## Limits

| Limit | Unit | Straddled by |
| --- | --- | --- |
| Dense Hessian workspace budget | bytes | gap #3 (Stage 1) |
| Maximum fitted coefficient count | coefficients after removing empty levels and fixed terms | gap #4 (Stage 2) |
| Worker count | threads | gap #8 (Stage 6) |
