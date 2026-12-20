# plsSEMflow 0.2.0 — Cheatsheet (4 pages, 94 functions)

Maintained textual source for `plsSEMflow-cheatsheet.pdf`. Function names verified against NAMESPACE (94 exports, 0 missing, 0 extra); roles are the real titles from `man/*.Rd`. The 18 S3 `print` methods are listed separately at the end and are not counted in the 94. No numerical results are depicted; code snippets are usage patterns.


## Page 1. Quick start, data, specification and native fitting

```r
meas <- pls_measurement(
  pls_reflective("SOIL",
    c("soil_om", "soil_cec", "soil_whc")),
  pls_reflective("YIELD",
    c("grain_yield", "biomass",
      "harvest_index")))
mod <- pls_model(meas, pls_structural(
  pls_path("SOIL", "YIELD")))
d <- pls_data("soil_crop")
fit <- pls_fit(mod, d, engine = "native",
               seed = 1L)
```

**Remember:** Declare the experimental unit and dependence before fitting, and reflective/composite/formative measurement per construct; the native engine estimates a composite (PLS-PM) model.

- `pls_tour()` — Guided PLS-SEM teaching tour
- `pls_data()` — Load a frozen agronomic teaching dataset
- `pls_datasets()` — Describe bundled agronomic teaching datasets
- `pls_design_audit()` — Audit experimental units and declared dependence before PLS-SEM
- `pls_aggregate_units()` — Explicitly aggregate continuous indicators to experimental-unit means
- `pls_preprocess_audit()` — Audit indicator types, missingness and measurement scales
- `pls_preprocess_split()` — Prepare an explicit training and assessment split without leakage
- `pls_cluster()` — Define a cluster variable for multilevel extensions
- `pls_sample_size()` — Approximate prospective sample size for PLS-SEM
- `pls_mc_small_sample()` — Prospective Monte Carlo assessment for small-sample models
- `pls_simulate()` — Simulate agronomic PLS-SEM teaching data from a model
- `pls_validation_case()` — Validate path recovery in a frozen simulation scenario
- `pls_reflective()` — Define a reflective construct
- `pls_composite()` — Define a composite construct
- `pls_formative()` — Define a formative composite
- `pls_higher_order()` — Define a higher-order construct
- `pls_measurement()` — Combine measurement specifications
- `pls_path()` — Define a direct structural path
- `pls_structural()` — Combine structural relations
- `pls_mediation()` — Define mediation
- `pls_moderation()` — Define moderation
- `pls_nonlinear()` — Define a nonlinear structural relation
- `pls_quadratic()` — Define a quadratic structural effect
- `pls_model()` — Build a complete PLS-SEM specification
- `pls_syntax()` — Convert a specification to backend syntax
- `pls_fit()` — Fit a PLS-SEM model
- `pls_scores()` — Extract latent/composite scores

*Alternative text:* Page 1 lists 27 functions for quick start, data, specification and native fitting: pls_tour, pls_data, pls_datasets, pls_design_audit, pls_aggregate_units, pls_preprocess_audit, pls_preprocess_split, pls_cluster, pls_sample_size, pls_mc_small_sample, pls_simulate, pls_validation_case, pls_reflective, pls_composite, pls_formative, pls_higher_order, pls_measurement, pls_path, pls_structural, pls_mediation, pls_moderation, pls_nonlinear, pls_quadratic, pls_model, pls_syntax, pls_fit, pls_scores.


## Page 2. Assessment, bootstrap, effects, prediction and groups

```r
pls_assess(fit)
boot <- pls_bootstrap(fit, R = 999L, seed = 1L)
pls_boot_ci(boot, component = "path")
pls_effects(fit, boot = boot)
pls_predict(fit, seed = 1L)
```

**Remember:** Report bootstrap R, seed, interval and resampling unit; establish MICOM invariance before multigroup claims; construct-score prediction is not indicator-level PLSpredict.

- `pls_assess()` — Assess measurement and structural results
- `pls_measurement_assess()` — Assess the measurement model
- `pls_measurement_interpret()` — Interpret native measurement diagnostics
- `pls_structural_assess()` — Assess the structural model
- `pls_structural_interpret()` — Interpret complete linear structural effects
- `pls_bootstrap()` — Bootstrap a fitted PLS-SEM model
- `pls_boot_ci()` — Extract bootstrap intervals
- `pls_boot_stability()` — Diagnose bootstrap interval stability and Monte Carlo precision
- `pls_jackknife()` — Delete-one-unit sensitivity for native PLS path models
- `pls_effects()` — Estimate direct, indirect, and total effects
- `pls_conditional_interpret()` — Conditional score associations and nonlinear sensitivity
- `pls_moderation_test()` — Two-stage score-based moderation sensitivity analysis
- `pls_nonlinear_test()` — Score-based polynomial nonlinear sensitivity analysis
- `pls_nonlinear_effects()` — Nonlinear effects analysis using cSEM
- `pls_endogeneity()` — Test endogeneity using the cSEM Hausman workflow
- `pls_predict()` — Cross-validated construct prediction
- `pls_test_uncertainty()` — Conditional predictive uncertainty on an independent test set
- `pls_cvpat()` — Run cSEM CVPAT
- `pls_mga()` — Native bootstrap multigroup comparison
- `pls_mga_uncertainty()` — Exploratory two-group bootstrap contrasts with shared sign orientation
- `pls_mgd()` — Test multigroup differences using cSEM
- `pls_micom()` — Run MICOM using cSEM
- `pls_heterogeneity()` — Route an unobserved-heterogeneity workflow
- `pls_rebus()` — REBUS-PLS unobserved heterogeneity analysis
- `pls_multilevel()` — Fit a multilevel PLS-SEM model using plssem
- `pls_ordinal()` — Fit an ordinal PLS/PLSc model using plssem
- `pls_ipma()` — Importance-performance map analysis using cSEM
- `pls_ipma_table()` — Extract cSEM importance and performance for publication
- `pls_ridge_structural()` — Experimental ridge structural regression from a correlation matrix

*Alternative text:* Page 2 lists 29 functions for assessment, bootstrap, effects, prediction and groups: pls_assess, pls_measurement_assess, pls_measurement_interpret, pls_structural_assess, pls_structural_interpret, pls_bootstrap, pls_boot_ci, pls_boot_stability, pls_jackknife, pls_effects, pls_conditional_interpret, pls_moderation_test, pls_nonlinear_test, pls_nonlinear_effects, pls_endogeneity, pls_predict, pls_test_uncertainty, pls_cvpat, pls_mga, pls_mga_uncertainty, pls_mgd, pls_micom, pls_heterogeneity, pls_rebus, pls_multilevel, pls_ordinal, pls_ipma, pls_ipma_table, pls_ridge_structural.


## Page 3. Engines, interoperability, graphics, tables and reports

```r
pls_capabilities()
pls_compare_engines(mod, d,
  engines = c("native", "cSEM"))
pls_publication_table(fit, boot = boot)
pls_report(fit, boot = boot)
```

**Remember:** Optional engines stay in Suggests via requireNamespace() and are never installed silently; never conflate composite and common-factor estimands across engines. Tables are the authoritative numeric record.

- `pls_capabilities()` — Inspect available engines and features
- `pls_backend_assess()` — Assess external models without conflating estimands
- `pls_backend_interval()` — Extract cSEM bootstrap path intervals with provenance
- `pls_backend_object()` — Extract the raw backend object
- `pls_backend_table()` — Extract named point estimates across engines
- `pls_compare_engines()` — Compare engines on a common model
- `pls_compare_external()` — Compare native parameters with external results
- `pls_validate_cross_engine()` — Compare numerically comparable engines
- `pls_csem_assess()` — Run cSEM post-estimation assessment
- `pls_external_capabilities()` — Inspect optional non-R interoperability targets
- `pls_export_external()` — Export a model/data bundle for external comparison
- `pls_import_external()` — Import a standardized external-results CSV
- `pls_julia_bundle()` — Create a Julia companion-analysis bundle
- `pls_python_seminr()` — Fit a PLS-SEM model using the optional seminr Python port
- `pls_bayes_compare()` — Bayesian covariance-based SEM companion analysis
- `pls_plot()` — Publication-oriented PLS-SEM plots
- `pls_plot_coefficients()` — Publication-ready coefficient plot for advanced PLS-SEM results
- `pls_plot_mga()` — Plot native two-group MGA differences with bootstrap intervals
- `pls_publication_plot()` — Plot publication diagnostics and effects
- `pls_interactive_plot()` — Interactive publication graphics with static alternative
- `pls_path_diagram()` — Draw a native structural and measurement path diagram
- `pls_present_model()` — Present a native PLS path diagram in progressive teaching stages
- `pls_save_plot()` — Save a publication figure
- `pls_table()` — Create publication-oriented tables
- `pls_table_advanced()` — Publication table for advanced coefficient results
- `pls_publication_table()` — Prepare an auditable publication table
- `pls_format_table()` — Format and export publication tables
- `pls_export_xlsx()` — Export a table to XLSX
- `pls_report()` — Write a reproducible Markdown report skeleton

*Alternative text:* Page 3 lists 29 functions for engines, interoperability, graphics, tables and reports: pls_capabilities, pls_backend_assess, pls_backend_interval, pls_backend_object, pls_backend_table, pls_compare_engines, pls_compare_external, pls_validate_cross_engine, pls_csem_assess, pls_external_capabilities, pls_export_external, pls_import_external, pls_julia_bundle, pls_python_seminr, pls_bayes_compare, pls_plot, pls_plot_coefficients, pls_plot_mga, pls_publication_plot, pls_interactive_plot, pls_path_diagram, pls_present_model, pls_save_plot, pls_table, pls_table_advanced, pls_publication_table, pls_format_table, pls_export_xlsx, pls_report.


## Page 4. 0.2.0 diagnostic layer: necessity, specification, missing data, selection

```r
pls_nca(fit, target = "YIELD", seed = 1L)
pls_cta(fit, seed = 1L)
pls_fit_test(fit, seed = 1L)
pls_cmb(fit, seed = 1L)
aud <- pls_audit(fit,
  representation = "composite")
aud$checklist[, c("item", "status")]
```

**Remember:** Feed pls_audit() with the diagnostic objects (cta=, fit_test=, cmb=, missing=, cipma=, boot=); not_assessed is never approval -- it records missing evidence.

- `pls_nca()` — Necessary condition analysis on native construct scores
- `pls_cipma()` — Combined importance-performance map analysis (cIPMA)
- `pls_cta()` — Confirmatory tetrad analysis (CTA-PLS)
- `pls_fit_test()` — Bootstrap test of overall model fit (SRMR, dULS, dG)
- `pls_cmb()` — Common method bias diagnostics (full-collinearity VIF and MLMV)
- `pls_missing()` — Audit and treat missing indicator data in a PLS-SEM model
- `pls_model_select()` — Predictive model selection among candidate PLS-SEM models
- `pls_conditional_mediation()` — Conditional (moderated) mediation in a declared two-stage formulation
- `pls_audit()` — Audit a PLS-SEM specification or fitted model

pls_audit() reviewer checklist (15 items): (1) construct representation declared; (2) CTA or theoretical mode justification; (3) HTMT with bootstrap interval; (4) overall fit test or omission rationale; (5) prediction and CVPAT reported together; (6-10) robustness: non-normality, endogeneity, heterogeneity, nonlinearity, heteroscedasticity; (11) common method bias; (12) missing data; (13) necessity (cIPMA/NCA) when IPMA is reported; (14) bootstrap reporting (R, seed, level, interval, unit); (15) method-choice sensitivity. Statuses: reported, attention, not_assessed, not_applicable.


*Alternative text:* Page 4 lists 9 functions for 0.2.0 diagnostic layer: necessity, specification, missing data, selection: pls_nca, pls_cipma, pls_cta, pls_fit_test, pls_cmb, pls_missing, pls_model_select, pls_conditional_mediation, pls_audit.


## S3 print methods (18, not counted in the 94 exports)

- `print.plssem_audit()`
- `print.plssem_bootstrap()`
- `print.plssem_cipma()`
- `print.plssem_cmb()`
- `print.plssem_conditional_mediation()`
- `print.plssem_cross_validation()`
- `print.plssem_cta()`
- `print.plssem_external_workflow()`
- `print.plssem_fit()`
- `print.plssem_fit_test()`
- `print.plssem_heterogeneity()`
- `print.plssem_mga()`
- `print.plssem_missing()`
- `print.plssem_model()`
- `print.plssem_model_select()`
- `print.plssem_nca()`
- `print.plssem_prediction()`
- `print.plssem_validation_case()`

*Alternative text:* 18 S3 print methods: print.plssem_audit, print.plssem_bootstrap, print.plssem_cipma, print.plssem_cmb, print.plssem_conditional_mediation, print.plssem_cross_validation, print.plssem_cta, print.plssem_external_workflow, print.plssem_fit, print.plssem_fit_test, print.plssem_heterogeneity, print.plssem_mga, print.plssem_missing, print.plssem_model, print.plssem_model_select, print.plssem_nca, print.plssem_prediction, print.plssem_validation_case.
