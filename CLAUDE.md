# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## Shared conventions

The portfolio’s shared rules (`workflow`, `r-package`, `ci`,
`native-code`, `correctness`, `assurance`) come from the
[r-skills](https://github.com/pedrobtz/r-skills) plugin’s `rules/`,
loaded at session start because of the marker above. Never copy them
here. Where this file and a shared rule disagree, this file wins for
this package. Cloud sessions do not load the plugin and run without
them. No vendored code is planned, so `native-code` applies only to the
package’s own C.

## What this is

`zuactglm` fits the penalised generalised linear models that set
insurance premiums (Poisson frequency, gamma severity, Tweedie pure
premium, plus binomial and Gaussian) with offsets and weights, in memory
or streamed in batches. Its penalties fuse adjacent factor levels,
smooth splines, enforce monotone relativities and drop terms, all as a
lasso or ridge on a reparametrised coefficient with box constraints,
solved by one engine. Its output is a tariff: relativities, merged-level
maps, lift, Gini and an export. No `Imports`; `Suggests` holds only
testthat and `zu*` packages. One shared object in C using R’s own BLAS
and LAPACK. It is not a boosting package, a general GAM package, a
rating engine, or (in v0.1.0) a mixed-model package.

The specification is
[.agents/design.md](https://pedrobtz.github.io/zuactglm/.agents/design.md),
adopted from RFC 0088. It outranks this file: `CLAUDE.md` orients, the
design decides.

## Current state

Scaffolded 2026-12-11 with `create-pkg.sh`; no functionality yet. The
roadmap in
[.agents/roadmap.md](https://pedrobtz.github.io/zuactglm/.agents/roadmap.md)
takes it to v0.1.0. `DESCRIPTION`’s `Title`, `Description` and
`Authors@R` are still the scaffold placeholders.

## Versions and dependents

`v0.1.0` issue: created by `pkg-roadmap`. Sibling packages that depend
on this one: none.

## Commands

Only the shared commands so far.

## Architecture

To be written as stages land; see
[.agents/design.md](https://pedrobtz.github.io/zuactglm/.agents/design.md).
The scaffold set up a C layer with `usethis::use_c()`: `src/zuactglm.c`
and `@useDynLib zuactglm, .registration = TRUE` in
[R/zuactglm-package.R](https://pedrobtz.github.io/zuactglm/R/zuactglm-package.R).

## Invariants that are easy to break

Fixed by the design before any code exists (section numbers are the
design’s):

- No dependency outside base R and `zu*` packages in any field but
  `Suggests: testthat` (D2), except knitr and rmarkdown in `Suggests`
  for the Get started vignette, as across the portfolio. Comparisons
  with `glmnet`, `glm2`, `smurf` and `statmod` run as a CI script
  outside the package, never as tests.
- Results are bit-identical across thread counts and between streamed
  and in-memory fits (§4.4, D7): rows are summed in fixed blocks, one
  thread per block, block sums added in block order. Any reordering of a
  floating-point sum breaks the audit guarantee.
- One code path for in-memory and streamed data (§4.3, D6). A separate
  in-memory shortcut would be a second engine to test.
- Every penalty goes through the one coordinate-descent solver (§4.2,
  D4): a new term type is a new reparametrisation, not a new solver.
- Non-convergence is an error (`zuactglm_error_converge`), never a
  warning (D12). Rows with zero exposure or weight are dropped and
  counted, never silently (§6.2); missing factor values are a
  `(missing)` level (§6.7).
- R functions carry the `act_` prefix, term constructors `t_*`; the
  public C prefix is `zag_` and other symbols are hidden (§3).

## Testing

Conformance suite: none yet; the design’s oracles (KKT,
[`glm()`](https://rdrr.io/r/stats/glm.html) without penalty, `zuqp` on
the inner problem, streaming bit-identity, invariance) are in §9.
Helpers: none yet. Runtime: none yet.

## Continuous integration

The shared r-actions workflows `r-cmd-check.yml`, `coverage.yml` and
`cran-release.yml`, plus the scaffold’s own `pkgdown.yaml`. The design
marks stage 6 (gctorture, benchmarks, README case study) as `full`.
