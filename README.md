# plsSEMflow

`plsSEMflow` is an integrated R workflow for partial least squares structural equation modeling (PLS-SEM), designed for research, teaching, model auditing, prediction, and publication-ready communication. Version 0.2.0, MIT license, 94 exported functions and 25 vignettes.

The package is intentionally **R-first**. Python, Julia, SmartPLS, WarpPLS, ADANCO, and spreadsheet-based tools are optional comparison or interoperability targets, not mandatory runtime requirements. The native PLS-PM engine needs only base R; optional engines (cSEM, seminr, plssem, plspm, lavaan, blavaan) and plotting/export helpers (ggplot2, plotly, flextable, officer, among others) live in `Suggests`.

## Design principles

1. Specify the scientific model before choosing an engine.
2. Distinguish common factors, composites, and formative specifications.
3. Diagnose the measurement model before interpreting structural paths.
4. Use bootstrap uncertainty as a first-class inferential layer.
5. Assess prediction, not only in-sample explanation.
6. Treat multigroup, nonlinear, ordinal, multilevel, and Bayesian workflows as explicit extensions with capability checks.
7. Keep a complete audit trail of engine selection and analytical decisions.
8. Prefer agronomic teaching examples, with frozen simulated datasets clearly labeled as teaching data.

## Installation

Install from GitHub with `remotes` (install it first if needed):

```r
install.packages("remotes")
```

Quick install (no vignettes):

```r
remotes::install_github("wep69/plsSEMflow")
```

Full install, with the 25 vignettes (requires pandoc; slower):

```r
remotes::install_github("wep69/plsSEMflow", build_vignettes = TRUE)
```

Install with all dependencies, including the packages in `Suggests` (ggplot2 for figures, optional engines such as cSEM and seminr, knitr/rmarkdown, testthat and others), and upgrade packages already installed:

```r
remotes::install_github("wep69/plsSEMflow", dependencies = TRUE, upgrade = "always")
```

Use `upgrade = "ask"` instead of `"always"` if you prefer to confirm each upgrade interactively. A short `pak` alternative:

```r
# install.packages("pak")
pak::pkg_install("wep69/plsSEMflow")
```

## Infographics

Twelve methodological infographics (scientific workflow, measurement model, small samples, bootstrap, design and prediction, effects, engines, local validation, necessity and cIPMA, specification and fit, missing data, model selection and conditional mediation) ship in `inst/infographics/` as SVG, PDF and PNG, with alternative texts. The compiled atlas is at <https://github.com/wep69/plsSEMflow/blob/main/inst/infographics/atlas-infograficos.pdf>. An illustrated companion series of ten vertical infographics (overview, measurement model, bootstrap and effects, the 0.2.0 diagnostic layer, out-of-sample prediction, multigroup and invariance, small samples, IPMA and management decisions, engines and interoperability, and reporting for publication) ships in `inst/infographics/imagem/` as PNG with alternative texts; its atlas is at <https://github.com/wep69/plsSEMflow/blob/main/inst/infographics/imagem/atlas-infograficos-imagem.pdf>. A dense English companion series of ten vertical infographics mapping the functions of each package layer — purpose, when to use each function, and a minimal usage example — ships in `inst/infographics/image-en/` as PNG with English alternative texts; its atlas is at <https://github.com/wep69/plsSEMflow/blob/main/inst/infographics/image-en/atlas-infographics-image-en.pdf>. Coefficients and loadings shown in those illustrations are schematic, not results from a real analysis. A four-page cheatsheet mapping all 94 exported functions, including the 0.2.0 diagnostic layer, is at [cheatsheet/plsSEMflow_cheatsheets_0.2.0.pdf](https://github.com/wep69/plsSEMflow/blob/main/cheatsheet/plsSEMflow_cheatsheets_0.2.0.pdf) (source and function map in `inst/cheatsheets/`).

## Diagnostic layer (0.2.0)

Version 0.2.0 adds a native diagnostic layer without changing the existing
API: necessary condition analysis and combined IPMA (`pls_nca()`,
`pls_cipma()`), confirmatory tetrad analysis, a bootstrap overall-fit test
against HI95/HI99 and common-method-bias screening (`pls_cta()`,
`pls_fit_test()`, `pls_cmb()`), missing-data audit and treatments
(`pls_missing()`: EM, EM-weighting, MI pooling via optional `mice`),
predictive model selection and conditional mediation
(`pls_model_select()`, `pls_conditional_mediation()`), a reviewer
checklist in `pls_audit()` fed by those result objects
(`not_assessed` means no evidence supplied, never approval), and matching
`pls_publication_table()` components copied unchanged from the objects.
Executed vignettes v22--v25 cover the layer end to end. GPL engines remain
optional `Suggests` adapters reached through `requireNamespace()`; the
package stays MIT with base-R Imports.

## Five worked examples

Each example below is self-contained: paste it into an R console with the package installed and it runs as shown (figures need the suggested ggplot2). Examples 1-2 are basic, 3-4 intermediate, 5 advanced. All numbers, tables and figures come from executing exactly this code (fixed seeds) against version 0.1.0.9030 (numbers unchanged in 0.1.1 and re-verified unchanged against the 0.2.0 tarball). Examples 2-5 use `soil_crop`, a frozen simulated teaching dataset shipped with the package (360 plots; soil quality, plant nutrition, crop vigor and yield) — teaching data, not field observations.

### Example 1 - Basic reflective model with known truth (simulation)

Two reflective constructs, three indicators each. The data are simulated with loadings 0.80 and a generator path of 0.60, so estimates can be compared with the truth.

```r
library(plsSEMflow)

m1 <- pls_model(
  measurement = pls_measurement(
    pls_reflective("SOIL",  c("s1", "s2", "s3")),
    pls_reflective("YIELD", c("y1", "y2", "y3"))
  ),
  structural = pls_structural(pls_path("SOIL", "YIELD"))
)

# Simulated data with known truth: loadings 0.80, generator path 0.60
d1 <- pls_simulate(m1, n = 300, seed = 42, loading = 0.80,
                   path_values = c("SOIL -> YIELD" = 0.60))
attr(d1, "population_latent_paths")

fit1 <- pls_fit(m1, d1, engine = "native")
pls_table(fit1, component = "loadings")
pls_table(fit1, component = "reliability")
pls_table(fit1, component = "paths")
pls_table(fit1, component = "r2")
pls_plot(fit1, type = "loadings")
```

![Example 1: estimated loadings](man/figures/readme-ex1-loadings.svg)

Loadings:

| Construct | Indicator | Loading |
|---|---|---|
| SOIL | s1 | 0.862 |
| SOIL | s2 | 0.869 |
| SOIL | s3 | 0.877 |
| YIELD | y1 | 0.859 |
| YIELD | y2 | 0.888 |
| YIELD | y3 | 0.856 |

Reliability and convergent validity:

| Construct | alpha | rhoC | AVE |
|---|---|---|---|
| SOIL | 0.838 | 0.903 | 0.756 |
| YIELD | 0.837 | 0.901 | 0.753 |

The estimated path SOIL -> YIELD is **0.404** with R2 = 0.164 for YIELD. Loadings (0.856-0.888) recover the simulated 0.80 with the usual PLS upward bias, alpha and rhoC exceed 0.80 and AVE exceeds 0.75 for both constructs. The path is below the generator coefficient (0.60) and below the standardized latent reference reported by `pls_simulate()` (0.514): plain PLS composites attenuate structural paths, which is exactly the bias the package's PLSc option (`estimator = "PLSc"` in `pls_fit()`) is meant to correct when a common-factor interpretation is intended.

### Example 2 - Mediation: direct, indirect and total effects

The full agronomic teaching model: soil quality (SOIL) affects vigor (VIGOR) directly and through plant nutrition (NUTR); vigor and nutrition drive yield (YIELD). `pls_mediation()` declares the mediated route and `pls_effects()` decomposes it.

```r
library(plsSEMflow)

d <- pls_data("soil_crop")   # 360 simulated plots shipped with the package

m <- pls_model(
  measurement = pls_measurement(
    pls_reflective("SOIL",  c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR",  c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
    pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
  ),
  structural = pls_structural(
    pls_path("SOIL", "NUTR"), pls_path("SOIL", "VIGOR"),
    pls_path("NUTR", "VIGOR"), pls_path("VIGOR", "YIELD"),
    pls_path("NUTR", "YIELD"),
    pls_mediation("SOIL", "NUTR", "VIGOR")
  )
)

fit <- pls_fit(m, d, engine = "native")
pls_table(fit, component = "paths")
pls_effects(fit)             # direct, indirect (via NUTR) and total effects
pls_plot(fit, type = "paths")
```

![Example 2: structural paths](man/figures/readme-ex2-paths.svg)

Structural paths:

| Path | Estimate |
|---|---|
| SOIL -> NUTR | 0.528 |
| SOIL -> VIGOR | 0.330 |
| NUTR -> VIGOR | 0.406 |
| VIGOR -> YIELD | 0.474 |
| NUTR -> YIELD | 0.277 |

Effect decomposition:

| From | To | Effect | Estimate |
|---|---|---|---|
| SOIL | NUTR | direct | 0.528 |
| SOIL | VIGOR | direct | 0.330 |
| NUTR | VIGOR | direct | 0.406 |
| VIGOR | YIELD | direct | 0.474 |
| NUTR | YIELD | direct | 0.277 |
| SOIL | VIGOR | indirect via NUTR | 0.215 |
| SOIL | VIGOR | total via NUTR | 0.544 |

Soil quality reaches vigor mostly through nutrition: the indirect effect via NUTR is **0.215**, on top of a direct effect of 0.330, for a total effect of **0.544**. The strongest single path is SOIL -> NUTR (0.528), followed by VIGOR -> YIELD (0.474). Point estimates alone do not say how stable these numbers are — that is Example 3.

### Example 3 - Bootstrap confidence intervals for the paths

Same model, now with case bootstrap (999 resamples, percentile intervals). For a final manuscript, increase `R` to a value justified for the study; the package never hard-codes a mandatory final value.

```r
library(plsSEMflow)

d <- pls_data("soil_crop")
m <- pls_model(
  measurement = pls_measurement(
    pls_reflective("SOIL",  c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR",  c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
    pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
  ),
  structural = pls_structural(
    pls_path("SOIL", "NUTR"), pls_path("SOIL", "VIGOR"),
    pls_path("NUTR", "VIGOR"), pls_path("VIGOR", "YIELD"),
    pls_path("NUTR", "YIELD")
  )
)
fit <- pls_fit(m, d, engine = "native")

boot <- pls_bootstrap(fit, R = 999, seed = 42)
pls_table(fit, component = "paths", boot = boot)
pls_plot(fit, type = "bootstrap", boot = boot)
```

![Example 3: bootstrap intervals](man/figures/readme-ex3-bootstrap.svg)

| Path | Estimate | Boot SE | 95% CI |
|---|---|---|---|
| SOIL -> NUTR | 0.528 | 0.037 | [0.454, 0.598] |
| SOIL -> VIGOR | 0.330 | 0.047 | [0.237, 0.421] |
| NUTR -> VIGOR | 0.406 | 0.047 | [0.311, 0.497] |
| VIGOR -> YIELD | 0.474 | 0.042 | [0.384, 0.554] |
| NUTR -> YIELD | 0.277 | 0.046 | [0.185, 0.366] |

Every 95% interval excludes zero. The best-determined path is SOIL -> NUTR, 0.528 [0.454, 0.598]; the least precise are the two paths into VIGOR and NUTR -> YIELD, whose intervals are about 0.18 wide. Extended bootstrap families (loadings, HTMT, R2 and more, from common resamples) are available with `extended = TRUE`; see below.

### Example 4 - Discriminant validity, effect sizes and out-of-sample prediction

HTMT checks that constructs are empirically distinct, f2 measures each path's contribution to R2, and `pls_predict()` runs repeated k-fold PLSpredict against a linear-model (LM) benchmark.

```r
library(plsSEMflow)

d <- pls_data("soil_crop")
m <- pls_model(
  measurement = pls_measurement(
    pls_reflective("SOIL",  c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR",  c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
    pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
  ),
  structural = pls_structural(
    pls_path("SOIL", "NUTR"), pls_path("SOIL", "VIGOR"),
    pls_path("NUTR", "VIGOR"), pls_path("VIGOR", "YIELD"),
    pls_path("NUTR", "YIELD")
  )
)
fit <- pls_fit(m, d, engine = "native")

pls_table(fit, component = "htmt")   # discriminant validity
pls_table(fit, component = "f2")     # effect sizes
pred <- pls_predict(fit, folds = 10, repeats = 10, seed = 42)
pred$summary                         # PLSpredict vs linear-model benchmark
pls_plot(fit, type = "prediction")
```

![Example 4: prediction assessment](man/figures/readme-ex4-prediction.svg)

HTMT (all pairs below the 0.85 threshold):

| Pair | HTMT |
|---|---|
| NUTR - SOIL | 0.617 |
| SOIL - VIGOR | 0.626 |
| NUTR - VIGOR | 0.661 |
| SOIL - YIELD | 0.458 |
| NUTR - YIELD | 0.634 |
| VIGOR - YIELD | 0.718 |

Effect sizes f2:

| Path | f2 |
|---|---|
| SOIL -> NUTR | 0.386 |
| SOIL -> VIGOR | 0.134 |
| NUTR -> VIGOR | 0.204 |
| VIGOR -> YIELD | 0.273 |
| NUTR -> YIELD | 0.093 |

PLSpredict summary (10 folds, 10 repeats):

| Construct | RMSE | LM RMSE | Q2 predict |
|---|---|---|---|
| NUTR | 0.850 | 0.853 | 0.275 |
| VIGOR | 0.770 | 0.778 | 0.407 |
| YIELD | 0.742 | 0.737 | 0.449 |

Discriminant validity holds (largest HTMT = **0.718**, VIGOR-YIELD). The largest f2 is SOIL -> NUTR (0.386, a large effect); NUTR -> YIELD contributes least (0.093). Out of sample, Q2 predict is positive for every endogenous construct (YIELD = **0.449**), and PLS beats the LM benchmark on RMSE for NUTR and VIGOR but not for YIELD (0.742 vs 0.737) — an honest mixed result: the model explains yield well in sample, yet a plain linear regression predicts it marginally better here.

### Example 5 - Advanced: multigroup analysis (irrigated vs rainfed)

`pls_mga()` fits the native engine separately in two groups and bootstraps the between-group difference of each path. Measurement invariance should be assessed first in real studies (`pls_micom()`); here the contrast is exploratory teaching output.

```r
library(plsSEMflow)

d <- pls_data("soil_crop")   # column `system`: irrigated (154) vs rainfed (206)
m <- pls_model(
  measurement = pls_measurement(
    pls_reflective("SOIL",  c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR",  c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
    pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
  ),
  structural = pls_structural(
    pls_path("SOIL", "NUTR"), pls_path("SOIL", "VIGOR"),
    pls_path("NUTR", "VIGOR"), pls_path("VIGOR", "YIELD"),
    pls_path("NUTR", "YIELD")
  )
)

mga <- pls_mga(m, d, group = "system", R = 499, seed = 42)
mga$comparison
pls_plot_mga(mga)
```

![Example 5: multigroup path differences](man/figures/readme-ex5-mga.svg)

| Path | Irrigated | Rainfed | Difference | 95% CI | p |
|---|---|---|---|---|---|
| SOIL -> NUTR | 0.534 | 0.530 | 0.005 | [-0.146, 0.145] | 0.970 |
| SOIL -> VIGOR | 0.291 | 0.361 | -0.070 | [-0.253, 0.115] | 0.505 |
| NUTR -> VIGOR | 0.411 | 0.408 | 0.003 | [-0.160, 0.194] | 0.946 |
| VIGOR -> YIELD | 0.520 | 0.443 | 0.077 | [-0.094, 0.269] | 0.325 |
| NUTR -> YIELD | 0.191 | 0.332 | -0.141 | [-0.353, 0.041] | 0.128 |

No path differs significantly between irrigation systems: every difference interval covers zero and the smallest p-value is 0.128 (NUTR -> YIELD, difference **-0.141**, stronger under rainfed). With 154 irrigated and 206 rainfed plots, differences of this size are within bootstrap noise — the correct conclusion is absence of evidence, reported with intervals, not a claim of identical mechanisms.

### Progressive teaching output

Use `pls_present_model(fit, lang="pt")` to obtain static diagrams in teaching order, or supply `html_file` and/or `pptx_file` to export progressive HTML disclosures and editable PowerPoint drawing primitives. Supply `boot=boot` to reveal the matching marginal intervals as a separate final stage. These optional exports do not refit the model. See the publication-output vignette for dependencies and limitations.

## Extended native bootstrap

For an existing native fit, request common resamples for measurement and structural diagnostics with `pls_bootstrap(fit, R=4999, seed=123, extended=TRUE)`. Extract families with `pls_boot_ci()` or the complete publication table with `pls_publication_table(fit, "bootstrap_diagnostics", boot=b)` after storing the bootstrap as `b`. Inspect `b$replicate_diagnostics`, `b$table$CI_status` and independent sampling units before interpreting intervals. Whole-cluster sampling requires `unit="cluster"` and the actual independent cluster column. The number of draws does not increase sample size. Cluster BCa is experimental.

### Bootstrap stability

`pls_boot_stability()` compares stored draw prefixes and interval methods and
reports marginal Monte Carlo rank bands for percentile/basic quantiles. These
are not confidence intervals for parameters; larger R cannot repair inadequate
sampling units or conditional bias from failed refits.

### Simulated agronomy workflows

See `system.file("examples", "README_10A.md", package="plsSEMflow")` for soil and crop physiology examples with 30 or 120 simulated independent plots, extended bootstrap, prediction, sensitivity and publication exports. No numerical results are certified until local R validation.

See `system.file("examples", "README_10B.md", package="plsSEMflow")` for simulated soil health, independent groups, and measurement-sensitivity scenarios with 30/120 plots per group. Contrasts are exploratory; measurement invariance is not established.

See `system.file("examples", "README_10C.md", package="plsSEMflow")` for simulated mediation, moderation and quadratic scenarios with 30/120 independent plots. Conditional products use fixed scores and joint paired bootstrap; no latent or causal mediation claim.

## Consistent publication options

Use `lang="pt"` or `lang="en"` in the modern publication interfaces. `digits`
controls display precision only. `decimal_mark=NULL` follows the language;
set `decimal_mark=","` or `decimal_mark="."` in `pls_format_table()`,
`pls_path_diagram()`, `pls_publication_plot()`, `pls_interactive_plot()` and
`pls_present_model()` to override it. Excel numeric cells retain their values
and use the application locale. Interactive tick formatting can depend on
Plotly or the browser; supplied hover and diagram labels use the display mark.
`palette="accessible"` or `palette="mono"` selects a publication palette.
`boot` must originate from the same fit. Regenerate old objects lacking
provenance. The legacy interfaces retain their original signatures and default
language, and are not automatically translated. See the publication vignette
and `inst/validation/API_CONVENTIONS_2026.md` in the source.

Development status: GitHub release, not a CRAN release. The package requires
R >= 4.1.0 for its core; optional engines can require newer R versions. All R
execution, documentation regeneration and release checks remain local gates.

See `inst/validation/RELEASE_SCOPE_2026.md` in the source for the current scientific scope and mandatory release gates. Simulation validation compares to a labelled standardized latent reference, not a certified PLS-score target; regenerate older validation-case results.

## Local release candidate validation

Version 0.2.0 is not runtime certified. On Windows, run `VALIDAR_WINDOWS.cmd` from an intact extracted source tree. No automatic publication.
