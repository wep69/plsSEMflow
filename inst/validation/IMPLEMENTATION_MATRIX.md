# plsSEMflow implementation matrix

This matrix distinguishes implemented package infrastructure from optional external engines and from workflows that require local runtime validation.

| Phase | Scope | Implementation status | Primary functions / artifacts |
|---|---|---|---|
| A | Architecture, classes, DSL, capability registry | Implemented | `pls_model()`, `pls_measurement()`, `pls_structural()`, `pls_capabilities()`, audit trail |
| B | PLS core, assessment, bootstrap | Implemented | native PLS-PM, `pls_assess()`, `pls_bootstrap()` |
| C | Mediation, moderation, HOC, prediction | Implemented | `pls_effects()`, `pls_moderation_test()`, HOC DSL/backends, `pls_predict()` |
| D | MICOM, MGA, heterogeneity, endogeneity | Implemented through native and optional specialist backends | `pls_mga()`, `pls_micom()`, `pls_mgd()`, `pls_rebus()`, `pls_endogeneity()` |
| E | Ordinal, categorical, nonlinear, multilevel | Implemented as optional-backend workflows plus native sensitivity tools | `pls_ordinal()`, `pls_nonlinear_test()`, `pls_nonlinear_effects()`, `pls_multilevel()` |
| F | Bayesian companion and experimental frontier | Implemented conservatively | `pls_bayes_compare()` is Bayesian CB-SEM companion; no false claim of native Bayesian PLS-SEM |
| G | Publication plots, tables, reports, teaching | Implemented | `pls_plot()`, `pls_table()`, advanced outputs, `pls_report()`, `pls_tour()` |
| H | Simulation, frozen tests, cross-engine validation | Infrastructure implemented | `pls_simulate()`, `pls_validation_case()`, `pls_validate_cross_engine()`, testthat, validation docs |
| I | Vignettes, pkgdown, CI, release scaffolding | Implemented as source infrastructure | 21 Rmd vignettes, `_pkgdown.yml`, GitHub Actions, roxygen source |

## Bootstrap as a transversal layer

For coefficient-bearing tables and figures, users can request bootstrap directly and choose the number of resamples. The relevant functions record `R`, confidence level, and interval method in returned data or figure metadata. Existing `plssem_bootstrap` objects can be reused to avoid unnecessary recomputation.

## Runtime caveat for this development artifact

The package source is designed for `roxygen2`-generated documentation and NAMESPACE. A machine with R and the selected optional backends is required to run `roxygen2::roxygenise()`, `devtools::document()`, unit tests, vignettes, and `R CMD check`. The development environment used to assemble this artifact did not provide an R executable, so the source has been statically audited but not represented as a completed local R CMD check.

Development checkpoint 03B: `pls_structural_interpret()` adds complete recursive linear direct, specific indirect, total indirect and total effects for the native engine. Paired percentile intervals and descriptive mediation categories are implemented but runtime-unverified. The legacy effects interface remains unchanged; prediction, moderation and nonlinear interpretation are separate future checkpoints.

## Extended native uncertainty (07A)

`pls_bootstrap(extended=TRUE)` returns native common-resample intervals for alpha, rhoC, AVE, HTMT, strict-positive HTMT2, endogenous R2, adjusted R2, fixed-score f2, and complete linear path decomposition. Percentile/basic/BCa methods are available, with experimental cluster BCa. Fit failures and undefined metrics are recorded; no extra runtime dependencies. `pls_boot_ci()` and `pls_publication_table(component="bootstrap_diagnostics")` extract the extended table. Runtime verification pending. IPMA, out-of-sample prediction and MGA uncertainty remain separate tasks.

## Missing-data and scale audit (09B)

`pls_preprocess_audit()` profiles original indicators, ordinal levels,
missingness patterns and complete finite rows/units without modifying data.
`pls_preprocess_split()` checks disjoint partitions and declared cluster IDs
before complete-case omission; its diagnostic scaling uses training data only.
Native preprocessing refuses infinities before omission; no native imputation
or automatic ordinal recoding. Backend missing-data choices require explicit
scientific justification and installed-engine validation. See
`PREPROCESSING_2026.md` for limitations and references.

## Current release scope (11B)

See [RELEASE_SCOPE_2026.md](RELEASE_SCOPE_2026.md) for the superseding scientific status matrix and mandatory runtime evidence. The general architecture labels above do not imply validated methods.
