# plsSEMflow

`plsSEMflow` is an integrated R workflow for partial least squares structural equation modeling (PLS-SEM), designed for research, teaching, model auditing, prediction, and publication-ready communication.

The package is intentionally **R-first**. Python, Julia, SmartPLS, WarpPLS, ADANCO, and spreadsheet-based tools are optional comparison or interoperability targets, not mandatory runtime requirements.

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

### Quick install (without vignettes)

```r
pak::pak("wep69/plsSEMflow")
```

### Full install (with vignettes)

```r
remotes::install_github("wep69/plsSEMflow", build_vignettes = TRUE)
```

## Minimal example

```r
library(plsSEMflow)

d <- pls_data("soil_crop")

m <- pls_model(
  measurement = pls_measurement(
    pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
    pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
  ),
  structural = pls_structural(
    pls_path("SOIL", "NUTR"),
    pls_path("SOIL", "VIGOR"),
    pls_path("NUTR", "VIGOR"),
    pls_path("VIGOR", "YIELD"),
    pls_path("NUTR", "YIELD")
  )
)

fit <- pls_fit(m, d, engine = "native")
pls_assess(fit)

boot <- pls_bootstrap(fit, R = 1999, seed = 260819)
pls_table(fit, component = "paths", boot = boot)
pls_plot(fit, type = "paths", boot = boot)
```

For a final manuscript, increase the number of bootstrap replications to a value justified for the study. The package never hard-codes a mandatory final value.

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

Development status: source audit only, not a CRAN release. The package requires
R >= 4.1.0 for its core; optional engines can require newer R versions. All R
execution, documentation regeneration and release checks remain local gates.

See `inst/validation/RELEASE_SCOPE_2026.md` in the source for the current scientific scope and mandatory release gates. Simulation validation compares to a labelled standardized latent reference, not a certified PLS-score target; regenerate older validation-case results.

## Local release candidate validation

Development checkpoint 0.1.0.9030 is not runtime certified. On Windows, run `VALIDAR_WINDOWS.cmd` or `Rscript --vanilla tools/validate_release.R quick` from an intact extracted source tree. See `tools/VALIDADOR_WINDOWS.md` for full validation, separate evidence logs and mandatory maintainer review. No automatic publication.
