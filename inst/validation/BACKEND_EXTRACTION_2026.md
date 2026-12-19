# Backend point extraction

Scope: continuous first-order recursive fits. External estimates retain backend
sign, scaling and statistical meaning. No harmonized bootstrap or reliability,
no automatic sign alignment and no proof of estimator equivalence. External
scores have backend row order, not a verified map to input observations.

| Engine | Paths | Measurement | R2 | Scores |
|---|---|---|---|---|
| native | declared keys | native | native | native |
| cSEM | target by source; named summary uses target ~ source | construct by indicator | named R2 | Construct_scores |
| seminr | source by target | indicator by construct | rSquared | construct_scores |
| plspm | target by source | name + block | inner_summary | scores |
| plssem | parameter_estimates lhs ~ rhs | =~ loadings only | pls_inspect r2.lv | not unified |

All external paths are extracted by declared model keys, including zero values;
missing or duplicate keys cause an error. Unknown schemas are rejected, not guessed.
The version recorded is the installed version at estimation, when available.
Capabilities describe implemented schema routes, not runtime certification.
Small N: inspect convergence, admissibility, independent units and sensitivity;
no external resampling is inferred from point estimates.

## Documentation checked 2026-12-16

- cSEM: https://floschuberth.github.io/cSEM/reference/csem.html and https://rdrr.io/cran/cSEM/src/R/postestimate_summarize.R
- seminr: https://search.r-project.org/CRAN/refmans/seminr/html/estimate_pls.html and https://rdrr.io/cran/seminr/src/R/library.R and https://rdrr.io/cran/seminr/src/R/report_paths_and_intervals.R
- plspm: https://search.r-project.org/CRAN/refmans/plspm/html/plspm.html and https://rdrr.io/cran/plspm/src/R/plspm.R
- plssem 0.2.0: https://cran.r-project.org/web/packages/plssem/refman/plssem.html and https://rdrr.io/cran/plssem/src/R/pls_unstandardized.R

The documented APIs and source schemas motivate the extraction. R execution,
including current-version parameter table and R2 details, remains pending.
