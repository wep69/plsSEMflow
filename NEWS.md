# plsSEMflow 0.2.0

* Reporting layer for the diagnostic modules: `pls_audit()` gains a
  reviewer `$checklist` (construct representation declared as composite vs
  common factor, CTA or theoretical mode justification, HTMT with bootstrap
  interval, overall fit test or omission rationale, prediction and CVPAT
  jointly with each piece labelled as what the package computes --
  construct-score cross-validation is not indicator PLSpredict and native
  score loss is not CVPAT -- robustness block for nonnormality,
  endogeneity, heterogeneity, nonlinearity and heteroskedasticity, common
  method bias screen, missing-data mechanism/percentage/method, necessity
  (cIPMA) when IPMA is reported, bootstrap settings, and method-choice
  sensitivity with estimator, weighting scheme, bootstrap/seed and software
  versions recorded). Items are `reported`, `attention`, `not_assessed`
  (no evidence supplied; never approval) or `not_applicable`, and are fed
  by the result objects above plus declarations. Existing audit fields and
  signatures are preserved; new arguments default to the previous
  behaviour. `pls_publication_table()` gains diagnostic components copied
  unchanged from their objects (bottleneck NCA/cIPMA, CTA verdicts, fit-test
  HI95/HI99, CMB and marker, missing data and patterns, model selection
  BIC/Akaike/score-loss/CVPAT, conditional indirect effects and index,
  audit checklist); numbers are never recomputed. Four executed vignettes
  (v22 necessity/cIPMA, v23 specification/fit/CMB, v24 missing data, v25
  model selection and conditional process) and updates to the reviewer,
  catalog, tutorial and publication vignettes.
* Validation of the 0.2.0 line (local, R 4.6.2): testthat suite without
  regression over the 0.1.1 baseline, all vignettes rendered, and
  `R CMD check --as-cran --no-manual` with the previously declared NOTEs
  (CRAN incoming feasibility for a new submission and slow cSEM adapter
  examples); exact counts are recorded in the phase reports. Declared
  limitations carry over from each module: fixed-score NCA/cIPMA and CMB,
  CTA non-rejection is not proof of reflective measurement, the native fit
  test tests the composite representation, missing-data mechanism verdicts
  are diagnostics and no method is consistent under MNAR without an
  explicit model, BIC/GM are in-sample score criteria, score loss is not
  CVPAT, and conditional mediation is a declared two-stage score
  formulation. Windows/multi-R validation remains outstanding; nothing was
  submitted to CRAN.
* Add predictive model selection `pls_model_select()` (native BIC and
  Geweke-Meese criteria per target equation with a declared saturated
  reference, Akaike weights from BIC differences, paired native
  construct-score cross-validation loss labelled as such -- not CVPAT --
  and indicator-level CVPAT for two candidates through the cSEM adapter)
  and conditional (moderated) mediation `pls_conditional_mediation()`
  (declared two-stage score formulation with index of moderated mediation,
  conditional indirect effects at moderator values, and bootstrap with
  refit), with `print` methods and bilingual cautions. Same-data and
  same-target requirements are enforced with actionable errors. No new
  Imports and no API change to existing functions.
* Add `pls_missing()` for missing indicator data: extended audit (percentages
  per variable/case, patterns, Little's MCAR test and missingness-observed
  associations as diagnostics), labelled listwise/mean reference methods,
  native EM (multivariate normal, MAR) single imputation, EM-weighting
  (PLS-PM on the EM expected-sufficient-statistics correlation matrix), and
  MI-bootstrap / bootstrap-MI pooling through the optional `mice` package
  (new Suggests; Rubin's rules deliberately not used, percentile pooling of
  bootstrap draws declared), with `print` method and bilingual cautions.
  No new Imports and no API change to existing functions.
* Add native specification, fit, and common-method-bias diagnostics:
  `pls_cta()` (confirmatory tetrad analysis with indicator borrowing and
  Benjamini-Hochberg correction), `pls_fit_test()` (Bollen-Stine bootstrap
  overall-fit test for SRMR/dULS/dG with estimated and saturated structural
  models explicit, plus a cSEM `testOMF()` adapter route), and `pls_cmb()`
  (full-collinearity VIF screen and measured latent marker variable
  diagnostics; no Harman/ULMC proof), with `print` methods and bilingual
  cautions. No new Imports and no API change to existing functions.
* Add native necessary condition analysis `pls_nca()` (CE-FDH/CR-FDH ceiling
  lines, effect size d, permutation test, bottleneck table, NCA-ESSE
  sensitivity) and combined importance-performance map analysis
  `pls_cipma()` (native IPMA with declared theoretical bounds plus NCA
  must-have/should-have classification), with `print` methods and bilingual
  cautions. `seminrExtras` joins Suggests for cross-validation only; no new
  Imports and no API change to existing functions.

# plsSEMflow 0.1.1

* Promote the 0.1.0.9030 development checkpoint to a regular release version
  (no API change: same 86 exports and 10 S3 print methods).
* Regenerate all help pages with roxygen2 (97 Rd, 96 with executable
  examples); the previous conservative Rd snapshots without examples are gone.
* Eliminate the two `R CMD check --as-cran` warnings: non-ASCII pt-BR strings
  are escaped in code (output unchanged) and all arguments are documented.
* Exercise the external adapters with the real engines installed
  (cSEM 0.7.1, seminr 2.6.0, lavaan 0.7.4, plspm 0.6.0): path estimates agree
  with the native engine and with the external packages called directly.
* Fix the seminr adapter rejecting arbitrary indicator names (e.g. `soil_om`);
  indicator names are now passed to seminr directly. Regression tests added.
* Fix `pls_nonlinear_effects()` not supplying `.dependent`/`.independent`/
  `.moderator` to `cSEM::doNonlinearEffectsAnalysis()`; they are now derived
  from the model's moderation relation. Regression test added.
* README: remotes installation, Infographics section with atlas link, and five
  executed worked examples with figures and tables.

# plsSEMflow 0.1.0.9030

* Prepare the final development checkpoint and local Windows release-evidence runner. Build and install the source archive in a separate copy and library, record actual tests, check logs, backend comparisons, examples and exports. No runtime certification or automatic CRAN submission.

# plsSEMflow 0.1.0.9029

* Correct the simulation validation reference to population standardized latent paths, preserving raw generator coefficients separately. Reject unsupported simulation specifications and invalid inputs. Add scientific release-scope matrix and source test inventory. No runtime certification. Regenerate older validation-case results before comparison.

# plsSEMflow 0.1.0.9028

* Harmonize display decimal marks in interactive and progressive graphics without changing numerical data. Guard legacy table, plot and report bootstrap provenance; label legacy plot intervals by the actual bootstrap level. Remove duplicate S3 help snapshots, complete pkgdown reference index and reconcile vignette titles. Runtime verification pending.

# plsSEMflow 0.1.0.9027

* Add simulated mediation, water moderation and quadratic teaching cases with N=30/120 independent plots. Separate linear baseline from fixed-score conditional regressions; joint paired bootstrap of exploratory conditional indirect products and moderation index. Runtime validation pending.

# plsSEMflow 0.1.0.9026

* Add simulated soil-health and independent-management-group teaching workflows with 30/120 plots per group and a measurement-change sensitivity scenario. Reuse exploratory aligned bootstrap contrasts; report measurement invariance as untested. Runtime validation pending.

# plsSEMflow 0.1.0.9025

* Add two reproducible simulated independent-plot agronomic teaching workflows (soil fertility and crop physiology), with N=30/120 scenarios, measurement and structural interpretation, extended bootstrap, score prediction, influence diagnostics and optional publication exports. Runtime validation pending.

# plsSEMflow 0.1.0.9024

* Add non-destructive preprocessing audit and explicit leakage-aware training/assessment split. Reject infinite native indicators before complete-case omission; strengthen prediction checks and document ordinal and missing-data policies. Runtime validation pending.

# plsSEMflow 0.1.0.9023

* Add explicit experimental-unit and resampling-group audit with compound keys, treatment replication counts, occasion duplication and small-group cautions. Add opt-in unit means with no implicit missing-value omission. Grouped resampling is not a multilevel model. Runtime validation pending.

# plsSEMflow 0.1.0.9022

* Compare complete common inputs using model-keyed loading orientation and aligned path differences. Preserve raw differences, report inconclusive alignment, and expose cSEM IPMA point tables and MICOM guards. Runtime validation pending.

# plsSEMflow 0.1.0.9021

* Add labelled input diagnostics, recursive backend path-product effects, native backend assessment dispatch and provenance-checked cSEM path percentile/basic intervals. Runtime validation pending.

# plsSEMflow 0.1.0.9020

* Add model-keyed point extraction across engines, retain exact zero paths, correct cSEM direction, expose external point tables and record schema/version metadata. No equivalence or external interval certification. Runtime validation pending.

# plsSEMflow 0.1.0.9019

* Add conditional external-test unit bootstrap and exploratory two-group path contrasts with shared sign orientation, validity guards and explicit scope. No naive CV confidence intervals, calibrated MGA test or IPMA bootstrap. Runtime validation pending.

# plsSEMflow 0.1.0.9018

* Add stored-draw interval stability diagnostics, paired method comparisons, conditional Monte Carlo rank bands and small-unit design cautions. No new inferential calibration or automatic method selection. Runtime validation pending.

# plsSEMflow 0.1.0.9017

* Extend native bootstrap on request to reliability, HTMT/HTMT2, endogenous R2 and adjusted R2, fixed-score f2 and complete recursive indirect/total effects. Record finite counts, interval status, refit failures, warnings, construct sign alignment and BCa deletion diagnostics. Add publication extraction with the actual interval method. Cluster BCa remains experimental; runtime validation pending.

# plsSEMflow 0.1.0.9016

* Add progressive model teaching stages, standalone HTML disclosure sections with embedded PNGs and optional editable DrawingML PowerPoint export. No autoplay, new inference or native PowerPoint animation. Runtime and accessibility checks pending.

# plsSEMflow 0.1.0.9015

* Add optional Plotly publication widgets, explicit interval toggles for path diagrams and effect/loading/weight plots, marginal interval-exclusion markers, text alternatives and self-contained HTML export via htmlwidgets and Pandoc. Other plots use ggplotly conversion. Browser, offline and runtime verification pending.

# plsSEMflow 0.1.0.9014

* Add accessible and monochrome publication styles, wrap controls, optional structural label repulsion, signed line styles, alternate text labels and UTF-8 sidecars. Add Cairo PDF export when available, lossless TIFF compression and opt-in visual snapshots. Runtime and baseline review pending.

# plsSEMflow 0.1.0.9013

* Add publication forest and lollipop plots, HTMT/HTMT2 and cross-loading heatmaps, conditional curves and slopes, fold-specific held-out prediction plots and exploratory MGA visualization. Store held-out score pairs in native prediction. SVG export uses the base Cairo device when available. Runtime and visual checks pending.

# plsSEMflow 0.1.0.9012

* Add a layered native path diagram with structural intervals, R2, measurement arrows and point loadings or weights. Dense layouts require visual inspection.

# plsSEMflow 0.1.0.9011

* Add publication table formatting and DOCX, XLSX, HTML and LaTeX export with bilingual headers and decimal display marks. Preserve numeric cells in Excel, with display controlled by its locale. Runtime checks pending.

# plsSEMflow 0.1.0.9010

* Add `pls_publication_table()` for native measurement, structural effects, conditional score regression, prediction, exploratory MGA and engine comparisons. Keep numeric precision, optional interpretation and procedure metadata. Preserve the legacy table API. Add bootstrap SE to HTMT and conditional outputs. IPMA and MICOM extraction, formatting and file exports remain pending. Runtime validation pending.

# plsSEMflow 0.1.0.9009

* Add bilingual fixed-score moderation and polynomial sensitivity, conditional mean curves and derivatives, optional cluster bootstrap and joint-support flags. Extend native construct-score prediction with grouped folds, training-mean Q2_score and benchmark availability diagnostics. Full latent interaction inference and indicator-level PLSpredict remain separate. Runtime validation pending.

# plsSEMflow 0.1.0.9008

* Add bilingual complete recursive structural path decomposition, paired percentile bootstrap intervals, mediation patterns and structural cautions. Record native bootstrap fit provenance. Preserve legacy effects interface. Runtime validation pending.

# plsSEMflow 0.1.0.9007

* Add strict-positive HTMT2, score-based Fornell-Larcker and cross-loadings; add bilingual native measurement interpretation with optional case or cluster percentile HTMT intervals and explicit undefined-draw guards. Runtime validation pending.

# plsSEMflow 0.1.0.9006

* Add native delete-one-case and delete-one-cluster sensitivity with sign alignment, original row provenance and failure diagnostics. No jackknife inference or automatic exclusions. Runtime validation pending.

# plsSEMflow 0.1.0.9005

* Add prospective Monte Carlo assessment with failure bounds and experimental ridge structural sensitivity from supplied correlations. Neither a full regularized PLSc estimator nor numerical validation is claimed.

# plsSEMflow 0.1.0.9004

* Add prospective inverse square root sample planning, independent-unit cautions and small-sample research roadmap. Update ecosystem verification. Regularized PLSc and design-specific inference remain planned, not implemented. Runtime verification pending.

# plsSEMflow 0.1.0.9003

* Guard undefined reliability, HTMT and fixed-score f2; diagnose numerical collinearity with auxiliary regressions; add adjusted R2, complete-case row provenance and explicit audit messages. Runtime verification pending.

# plsSEMflow 0.1.0.9002

* Validate recursive models and hierarchy, reject malformed relations, preserve measurement modes and requested estimators in adapters, check native regression rank, and flag non-convergence. Unsupported translations now fail explicitly. Runtime verification pending.

# plsSEMflow 0.1.0.9001

## Development audit

* Correct release status, native prediction scaling, resampling configuration and advanced-model guards. Runtime validation remains pending.

# plsSEMflow 0.1.0

## Initial source version (CRAN publication not verified)

### Defect fixes from the behavioural audit

* `pls_compare_engines()` now returns the `comparison` table and a `reference`
  engine name, which the function name always promised.
* `pls_validate_cross_engine()` no longer fails with
  `replacement has 1 row, data has 0` when a non-native engine is requested.
  The cSEM adapter now reads the square `Estimates$Path_estimates` matrix that
  cSEM 0.6 returns, the `length(NA)` guard that let an `NA` column index slip
  through was corrected, and an engine that yields no comparable paths is now
  named in the error message instead of surfacing a cryptic `rbind` failure.
* `pls_mgd()` takes `(model, data, group)`, mirroring `pls_mga()`, and routes
  through `cSEM::csem()` with one data frame per group, which is what produces
  the `cSEMResults_multi` object that `cSEM::testMGD()` requires. The previous
  single-fit signature could not reach a working call.
* `pls_cvpat()` accepts a second fit, because `cSEM::testCVPAT()` compares two
  models. A single fit is now refused with an actionable message.
* `pls_endogeneity()` explains that cSEM records instruments at estimation time,
  so no test-time argument can supply them, instead of surfacing cSEM's internal
  "Instruments required".
* `pls_rebus()` gained `n_classes`. `plspm::rebus.pls()` reads the number of
  classes from the console with `scan(file = "")`, which blocks in a
  non-interactive session; outside an interactive one the function now refuses
  with instructions rather than hanging.
* `pls_bootstrap(unit = "cluster")` validates that `cluster` is a single column
  name and lists the available columns when it is not, instead of failing with
  an internal coercion message. The result now records the grouping actually
  used in `cluster`, the name in `cluster_name`, and the count in
  `n_clusters`.
* Functions that accept `seed` no longer rewind the caller's random stream:
  `pls_simulate()`, `pls_bootstrap()`, `pls_predict()`, `pls_mga()`,
  `pls_moderation_test()` and `pls_nonlinear_test()` restore `.Random.seed` on
  exit.
* `pls_moderation_test()` names the construct that is missing or non-numeric,
  which previously surfaced as a row-count mismatch from the interaction term.
* `pls_ordinal()` gives `ordered` a default of `character(0)` instead of
  requiring it.
* `pls_simulate()` documents that `path_values` are structural coefficients
  rather than the correlations the engine recovers, and now returns the implied
  correlation matrix in the `implied_cor` attribute.
* `pls_syntax()` documents that `dialect` only changes the higher-order line.

### Features

* Integrated workflow for partial least squares structural equation modeling (PLS-SEM).
* Native continuous linear PLS-PM engine for R.
* Semantic model specification for reflective, composite, formative, mediation, moderation, nonlinear and higher-order relations.
* User-controlled bootstrap with path, loading and weight confidence intervals.
* Measurement and structural assessment helpers.
* Prediction, multigroup, advanced-backend adapters and publication outputs.
* Agronomic teaching datasets and extended foundations-to-advanced tutorial.
* REBUS-PLS routing and explicit external FIMIX-PLS/PLS-POS workflow descriptors.
* Frozen simulation and cross-engine validation scaffolds.
* Advanced publication coefficient/MGA plots and tables.
* Direct, indirect and total-effect bootstrap intervals for native mediation workflows.
* Public API example catalog with at least three vignette examples per exported function.
* Optional adapters to cSEM, seminr, plssem, plspm, lavaan, and blavaan.

## Validation

* R CMD check --as-cran: 0 ERRORs, 0 WARNINGs, 0 NOTEs.
* testthat: 25 tests, 0 failures, 0 errors, 0 skips.
* 21 vignettes built successfully.
* win-builder R-devel and R-release: passed.
* CI GitHub Actions configured (Windows, macOS, Ubuntu).
