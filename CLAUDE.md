# CLAUDE.md

<!-- markdownlint-disable-next-line MD013 -->
This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Shared conventions

<!-- r-skills: shared-rules -->

The portfolio's shared rules (`workflow`, `r-package`, `ci`, `native-code`,
`correctness`, `assurance`) come from the
[r-skills](https://github.com/pedrobtz/r-skills) plugin's `rules/`, loaded at
session start because of the marker above. Never copy them here. Where this
file and a shared rule disagree, this file wins for this package. Cloud
sessions do not load the plugin and run without them. No vendored code is
planned, so `native-code` applies only to the package's own C.

## What this is

`zuactglm` fits the penalised generalised linear models that set insurance
premiums (Poisson frequency, gamma severity, Tweedie pure premium, plus
binomial and Gaussian) with offsets and weights, in memory or streamed in
batches. Its penalties fuse adjacent factor levels, smooth splines, enforce
monotone relativities and drop terms, all as a lasso or ridge on a
reparametrised coefficient with box constraints, solved by one engine. Its
output is a tariff: relativities, merged-level maps, lift, Gini and an export.
No `Imports`; `Suggests` holds testthat, `zu*` packages and the exceptions
below. One shared object in C using R's own BLAS and LAPACK. It is not a
boosting package, a general GAM package, a rating engine, or (in v0.1.0) a
mixed-model package.

The specification is [.agents/design.md](.agents/design.md), adopted from
RFC 0088. It outranks this file: `CLAUDE.md` orients, the design decides.

## Current state

Stage 0 establishes the package identity, runtime diagnostics and error classes.
The engine starts in Stage 1. See the [roadmap](.agents/roadmap.md).

## Versions and dependents

The [v0.1.0 issue](https://github.com/pedrobtz/zuactglm/issues/1) tracks the
first release. No sibling package depends on zuactglm yet.

## Commands

After installing the package, run `Rscript tools/ci-run-tests.R` from the
checkout. Set `ZUACTGLM_TEST_SEED` to replay the printed shuffle seed;
`ZUACTGLM_TEST_SHUFFLE=true` shuffles `tests/testthat.R` the same way. The C
core's driver: `make -C ctest check`, and `asan`, `omp` and `valgrind` for
its sanitizer, OpenMP and memcheck builds.

## Architecture

`src/zuactglm.c` registers the native build-flags query and disables lookup
by string. The sole exported native symbol is `R_init_zuactglm`.
`R/info.R` combines the installed binary's flags with R's runtime BLAS and
LAPACK information. Internal `abort_data()`, `abort_size()` and
`abort_converge()` in `R/conditions.R` signal the design's condition classes.

## Invariants that are easy to break

Fixed by the design before any code exists (section numbers are the design's):

- No dependency outside base R and `zu*` packages in any field but
  `Suggests: testthat` (D2), except knitr and rmarkdown in `Suggests` for the
  Get started vignette and withr for the tests' `local_seed()` and
  `local_tempdir()`, which the shared rules require, as across the
  portfolio. Comparisons with `glmnet`, `glm2`, `smurf` and `statmod` run as
  a CI script outside the package, never as tests.
- Results are bit-identical across thread counts and between streamed and
  in-memory fits (§4.4, D7): rows are summed in fixed blocks, one thread per
  block, block sums added in block order. Any reordering of a floating-point
  sum breaks the audit guarantee.
- One code path for in-memory and streamed data (§4.3, D6). A separate
  in-memory shortcut would be a second engine to test.
- Every penalty goes through the one coordinate-descent solver (§4.2, D4): a
  new term type is a new reparametrisation, not a new solver.
- Non-convergence is an error (`zuactglm_error_converge`), never a warning
  (D12). Rows with zero exposure or weight are dropped and counted, never
  silently (§6.2); missing factor values are a `(missing)` level (§6.7).
- R functions carry the `act_` prefix, term constructors `t_*`; the public C
  prefix is `zag_` and other symbols are hidden (§3).

## Testing

The identity tests compare the numerical libraries to base R, inspect the
loaded binary's exports using nm or Windows objdump, check registered-only
calls, and catch the three error classes. The native coverage job runs the
shuffled installed suite. Model oracles are tracked in
[the assurance file](.agents/assurance.md).

## Continuous integration

The shared r-actions callers run R CMD check, R and native coverage, assurance,
pkgdown and CRAN release tagging. Quick pull requests use Linux R-release and
a CRAN-like container. The full profile adds the OS matrix including Windows
R-devel and the remaining containers. Checks run on pull requests, schedules
and dispatch, but coverage and pkgdown never on a pull request. Main pushes deploy pkgdown; committing a CRAN submission record
triggers the release workflow. R CMD check and the sanitizers run the suite
shuffled. platforms.yaml runs the C driver on each OS through
`tools/ci/platform.sh`.
