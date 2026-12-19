# Scientific scope and release gates

Checkpoint 11C, 0.1.0.9030. Source review only. No R execution, installed-engine compatibility test, coverage study, rendered-document inspection or CRAN check is certified. A feature with code is not necessarily a validated estimator. The historical implementation summary is not the current release statement.

| Domain | Current source implementation | Scientific or runtime gate |
|---|---|---|
| Native estimation | Recursive continuous first-order PLS-PM, Mode A/B | Convergence, numerical reference and model-specific recovery; no native PLSc |
| Factor/composite distinction | DSL and external PLSc routing | Verify actual estimator, admissibility and versions; no equivalence by naming |
| Measurement | Alpha, rhoC, AVE, HTMT, strict-positive HTMT2, score-based Fornell-Larcker, cross-loadings and VIF | Verify applicability, singular cases, reliability definitions and uncertainty; no automatic item deletion |
| Effects | Recursive linear path products, mediation classes and marginal bootstrap intervals | Verify paired draws, missing paths, sign orientation and coverage; no automatic causality |
| Conditional effects | Fixed-score moderation and polynomial sensitivity; simulated conditional indirect product | Measurement uncertainty is not propagated; no validated latent moderated mediation |
| Prediction | Score-level grouped repeated CV and independent external-test bootstrap conditional on training | No complete indicator-level native PLSpredict or validated CVPAT workflow; dependent fold errors are not IID |
| IPMA | cSEM point extraction and tables | Verify scales, named keys and backend release; IPMA bootstrap not implemented |
| MGA and MICOM | Exploratory oriented group contrasts and specialist cSEM routing | No calibrated group inference or certified measurement invariance; verify configural conditions and exchangeability |
| Bootstrap | Case/cluster, percentiles/basic/BCa, extended diagnostics, endpoint stability | Cluster BCa experimental; no validated few-cluster calibration, stratified/hierarchical/studentized/wild cluster bootstrap |
| Small N | Inverse square root screen, Monte Carlo driver, structural ridge sensitivity, deletion diagnostics | Gamma-exponential and full regularized PLSc not implemented; verify estimand-specific power, bias, failure rates and coverage |
| Design and missing data | Unit audit, explicit aggregation, grouped splits, training-only scaling, complete cases | No native hierarchical covariance, temporal/spatial inference, multiple imputation or ordinal estimator; backend-specific validation required |
| Additional methods | Specialist routing and descriptors, Bayesian CB-SEM companion | NCA, full confirmatory composite analysis workflow, PLS-specific Gaussian copula, segmentation and GSCA require dedicated validation/development; not native certified estimators |
| Publication | Bilingual modern interfaces, static/interactivity and optional exports | Check actual Word, Excel, LaTeX, HTML, PDF, SVG, TIFF, PNG, PowerPoint and offline behavior; approve visual snapshots locally |
| Examples | Six frozen teaching datasets and three script suites (10A/B/C) | Execute 12 scenarios, check export logs, simulated labels and units; no experimental findings |
| Documentation | 21 source vignettes, Rd snapshots, pkgdown index | Roxygen regeneration, all vignette builds, reference links, full Portuguese translation pending |

## Estimand audit for simulation

`pls_simulate()` standardizes endogenous latent scores in each sample. The input coefficients are therefore not directly the population standardized latent coefficients, and neither necessarily equals the population PLS score estimand. For a recursive equation with independent disturbance and unit-variance parents, let b denote the raw generator vector, C the population parent correlation matrix and sigma the disturbance SD. The population standardized latent coefficients are b / sqrt(b' C b + sigma^2). The covariance with previously generated constructs follows the same linear transformation. The generator now returns both population reference and realized sample latent correlation. This is a population-limit reference, not the exact finite-sample distribution after sample standardization.

`pls_validation_case()` preserves the column names `truth`, `bias` and `covered`, but corrects their reference to the population standardized latent paths. It appends `generator_coefficient` and `target`. Previously stored results must be regenerated; comparisons between old and new bias/coverage columns are not valid without reconciling targets. `covered` means interval inclusion for one realization only. A Monte Carlo study requires a target defined for the actual method, prespecified repeated scenarios, failure accounting and Monte Carlo uncertainty. See the simple observed-composite pilot, which targets an explicitly generated population correlation, and the small-sample protocol for further scenarios. Do not use latent-reference inclusion to certify ordinary PLS-PM interval calibration.

## Mandatory release evidence

- Clean installation from a built source tarball; record R version, OS, dependency versions, seed and archive hash.
- Roxygen regeneration and review of the actual NAMESPACE, usage and examples; compare API against the source contract.
- Execute full test suite and record passed, failed, skipped and warnings. A source block count or a skipped backend is not a pass; line/branch coverage remains unmeasured until runtime instrumentation.
- R CMD check --as-cran including manual and vignettes, with zero errors/warnings and explicit disposition of every note; no unreviewed skip as evidence of optional-engine support.
- Frozen comparable cross-engine cases with versions, convergence, common sample, sign orientation, estimand and tolerance justification. Inspect all failures and unavailable engines; do not silently exclude them.
- Separate pilot and confirmatory numerical validation: small N, multi-indicator measurement, few/unequal clusters, missingness, group invariance, prediction, and interval stability. Set acceptance criteria before running simulations. Report failed runs and conditional versus unconditional performance.
- Inspect all publication exports and pkgdown, verify offline HTML and editable slide elements, approve vdiffr snapshots, record any missing tools.
- Verify authorship/maintainer contact and intended release scope with the maintainer; unresolved optional features must stay explicitly labelled. No CRAN publication claim until actual publication.

The automated local validator is provided in the development ZIP (tools/VALIDADOR_WINDOWS.md). These gates are not satisfied merely by generating a validator or a ZIP.
