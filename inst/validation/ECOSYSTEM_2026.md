# PLS-SEM ecosystem snapshot used for `plsSEMflow`

**Verification date:** 2026-08-19

This file records the software landscape used to design the capability registry and validation tiers. It is documentation, not a guarantee that every external package or commercial product will retain the same interface in future releases.

## R

### seminr

- CRAN version checked: **2.4.2**, published 2026-02-18.
- Scope: model specification, PLS-SEM/PLSc, CB-SEM/CFA, interactions, bootstrap, prediction and multigroup workflows.
- Source checked: https://CRAN.R-project.org/package=seminr

### cSEM

- CRAN version checked: **0.6.1**.
- Scope: PLS-PM, PLSc, ordPLSc, robustPLSc, GSCA/GSCAm/GCCA and post-estimation including assessment, inference, prediction, CVPAT, MICOM, MGD, Hausman endogeneity testing, IPMA and nonlinear-effects analysis.
- Sources checked: https://CRAN.R-project.org/package=cSEM and https://floschuberth.github.io/cSEM/

### plssem

- CRAN version checked: **0.1.3**, published 2026-07-03.
- Development pkgdown documentation observed as **0.1.4** during the verification date.
- Scope: complex PLS/PLSc with categorical/ordinal data, nonlinear relations, higher-order models, parallel bootstrap and multilevel random-intercept/random-slope structures.
- Sources checked: https://CRAN.R-project.org/package=plssem and https://kss2k.github.io/plssem/

### plspm

- CRAN version checked: **0.6.0**, published 2025-09-26.
- Scope: classical PLS-PM, metric/nonmetric data and REBUS analysis.
- Source checked: https://CRAN.R-project.org/package=plspm

## Python

### seminr-py

- Repository: https://github.com/sem-in-r/seminr-py
- The project describes itself as a Python port of `seminr`, with PLS-SEM/PLSc, bootstrap, assessment, PLSpredict, MGA and CB-SEM/CFA functionality.
- Role in `plsSEMflow`: optional parity/benchmark bridge through `reticulate`; never a mandatory dependency.

### plspm-python

- Repository: https://github.com/GoogleCloudPlatform/plspm-python
- Scope documented by the project: Mode A/Mode B PLS-PM, higher-order constructs, metric/nonmetric data, missing data and multicore bootstrap.
- Role in `plsSEMflow`: optional external benchmark. The project itself states that it is not an officially supported Google product.

## Julia

### StructuralEquationModels.jl

- Documentation: https://structuralequationmodels.github.io/StructuralEquationModels.jl/stable/
- Scope: extensible linear SEM, ML, GLS, FIML, regularization, multigroup SEM and custom loss functions.
- Role in `plsSEMflow`: optional SEM research and benchmarking bridge. It is **not** treated as a native PLS-SEM backend.

## Specialized/commercial software

### SmartPLS 4

- Documentation: https://www.smartpls.com/documentation/
- Relevant documented procedures include PLS-SEM, PLSc, bootstrapping, PLSpredict, CVPAT, mediation, moderation, higher-order models, IPMA, NCA, endogeneity/Gaussian copula approaches, FIMIX-PLS, PLS-POS, MGA and MICOM.
- Current bootstrap documentation describes user-selectable resamples and approximately 10,000 subsamples for final results, with percentile, studentized and BCa interval options.
- Role: external benchmark and workflow reference, not a runtime dependency.

### WarpPLS

- Official site: https://warppls.com/
- Stable version reported by the official site on the verification date: **8.0**.
- Role: external nonlinear PLS-based SEM benchmark.

### XLSTAT

- PLS-PM documentation: https://www.xlstat.com/solutions/features/pls-path-modelling
- Role: spreadsheet-based external benchmark where appropriate.

### ADANCO

- Role: optional external commercial validation when a licensed local installation and an export format are available.
- No version is hard-coded in `plsSEMflow`; users should record the version used in each validation study.

## Design consequence

The package does not force equivalence among ecosystems. A capability is routed only to an engine that actually supports the intended estimator. Python and Julia remain optional. Commercial software is never required to install or run the R core.

## Update of 2026-12-15

The August snapshot above is historical. The following CRAN listings were checked on 2026-12-15; these are published versions, not locally installed or tested versions.

| Package | CRAN version | Source |
|---|---|---|
| cSEM | 0.7.1 | https://cran.r-project.org/package=cSEM |
| seminr | 2.6.0 | https://cran.r-project.org/package=seminr |
| plssem | 0.2.0 | https://cran.r-project.org/package=plssem |
| plspm | 0.6.0 | https://cran.r-project.org/package=plspm |
| gesca | 1.0.5 | https://cran.r-project.org/package=gesca |

cSEM supports composite and factor approaches and an indicator-level prediction benchmark; seminr provides measurement and structural DSL, bootstrap and predictive workflows; plssem addresses categorical, nonlinear and multilevel specifications; plspm provides classical PLS-PM and nonmetric methods; gesca implements GSCA, which is a different estimand and must not be substituted for PLS-PM. Adapter compatibility remains unverified. The cSEM reference for CVPAT explicitly compares models on the same data: https://floschuberth.github.io/cSEM/reference/testCVPAT.html . The earlier/later-stage interpretation was incorrect.

Other historical ecosystem entries (Python, Julia and commercial software) have not been reverified during this initial audit. They remain optional targets, not validated features.

## Verified methodological starting references

- Dijkstra and Henseler (2015), Consistent Partial Least Squares Path Modeling, https://doi.org/10.25300/MISQ/2015/39.2.02 . PLSc for common-factor targets, not a blanket correction for composites.
- Henseler, Ringle and Sarstedt (2015), A new criterion for assessing discriminant validity in variance-based structural equation modeling, https://doi.org/10.1007/s11747-014-0403-8 . HTMT; Fornell-Larcker and cross-loadings are supplementary.
- Roemer, Schuberth and Henseler (2021), HTMT2, https://doi.org/10.1108/IMDS-02-2021-0082 . Geometric means for congeneric measurement; assess sign and zero-correlation conditions.
- Shmueli et al. (2019), Predictive model assessment in PLS-SEM, https://doi.org/10.1108/EJM-02-2019-0189 . Holdout predictions and meaningful benchmarks.
- Liengaard et al. (2021, online 2020), Prediction Coveted, Yet Forsaken? https://doi.org/10.1111/deci.12445 . Compare paired prediction losses using common folds.
- Zhao, Lynch and Chen (2010), Reconsidering Baron and Kenny, https://doi.org/10.1086/651257 . Classify mediation with uncertainty for direct and indirect effects.
- Henseler, Ringle and Sarstedt (2016), Testing measurement invariance of composites using partial least squares, https://doi.org/10.1108/IMR-09-2014-0304 . MICOM before group comparison.
- Schuberth, Henseler and Dijkstra (2018), Confirmatory Composite Analysis, https://doi.org/10.3389/fpsyg.2018.02541 . Test implications of the composite model.
- Dul (2016), Necessary Condition Analysis, https://doi.org/10.1177/1094428115584005 . Distinct necessity estimand; not an indirect path or regression significance test.
- Park and Gupta (2012), Handling Endogenous Regressors by Joint Estimation Using Copulas, https://doi.org/10.1287/mksc.1120.0718 . Foundational copula approach, not a universal PLS correction.
- Ringle and Sarstedt (2016), Gain more insight from your PLS-SEM results, https://epub.ub.uni-muenchen.de/96124/ . IPMA requires a meaningful scale and specified target.

FIMIX-PLS, PLS-POS, REBUS, GSCA and PLS-specific copula implementation literature require a dedicated second research pass before any new native estimator is proposed.

## Research checkpoint 2026-12-16

The five R CRAN listings in the December update were checked again on 2026-12-16. Versions unchanged. Official reference manuals used for scope:

| Engine | Documented capabilities | Integration decision |
|---|---|---|
| cSEM 0.7.1 | PLS-PM, PLSc, ordPLSc, GSCA and extensions; resampling, fixed or estimated weights, assessment | Preferred broad validation reference; not every feature is exposed by the wrapper |
| seminr 2.6.0 | PLS/PLSc, CB-SEM, measurement DSL, bootstrap, predictive workflows | Check mixed factor/composite PLSc behavior; manual reports changes from pre-2.6.0 estimates |
| plssem 0.2.0 | Complex categorical, nonlinear and multilevel PLS/PLSc | Validate adapter against current signatures; external MI is not built-in MI |
| plspm 0.6.0 | Classical PLS-PM, metric/nonmetric blocks, REBUS | Classical benchmark; avoid blocking interactive REBUS calls |
| gesca 1.0.5 | GSCA, constrained single/multiple groups and second order | Distinct estimand; optional benchmark, no native adapter in this checkpoint |
| plsSEMflow native | Continuous recursive linear PLS-PM | No PLSc, regularized PLSc, ordinal or hierarchical inference claim |

Manuals: https://cran.r-project.org/web/packages/cSEM/refman/cSEM.html ; https://cran.r-project.org/web/packages/seminr/refman/seminr.html ; https://cran.r-project.org/web/packages/plssem/refman/plssem.html ; https://cran.r-project.org/web/packages/plspm/refman/plspm.html ; https://cran.r-project.org/web/packages/gesca/refman/gesca.html . No local R package versions or runtime compatibility verified. The older Python, Julia and commercial entries remain historical, pending separate verification.

Small-sample research is now tracked in [SMALL_SAMPLE_2026.md](SMALL_SAMPLE_2026.md). Implemented planning heuristic only; prospective simulation, regularization and small-cluster inference require further development and validation. PLS-specific copula application: Hult et al. (2018), https://doi.org/10.1509/jim.17.0151 ; identification assumptions and distribution of endogenous regressors must be checked. PLS-POS overview: https://smartpls.com/documentation/algorithms-and-techniques/prediction-and-segmentation/pos/ ; segmentation is exploratory and prone to local optima. Dedicated primary reference verification and comparative method tests continue in 02B.
