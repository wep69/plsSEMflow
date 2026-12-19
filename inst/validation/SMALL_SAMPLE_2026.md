# Small samples in agricultural PLS-SEM

Research checkpoint 2026-12-16. Prospective protocol, not executed simulation evidence.

## Planning

PLS does not create information unavailable in the sample. Determine the estimand (composite versus common factor), minimum relevant effect, independent unit, reliability, expected collinearity, missingness, and number of parameters. Do not use the ten-times rule as a release or analysis gate. A sample can be inadequate even when all regressions have full rank. The number of rows, complete rows, plots, randomized units, farms and blocks are different quantities; identify the relevant unit for each hypothesis. No universal cutoff at 20, 30, 50 or 100. For multiple groups, plan per group and for differences, not just for the pooled data.

`pls_sample_size()` is a screening heuristic, using N = ceiling((2.486 / abs(beta))^2), for prospective standardized path magnitude <= 1, directional alpha=.05, target power=.80. A two-sided analysis, multiple testing, unreliable measures, dependencies, moderation and indirect effects require more explicit calculations. The gamma-exponential approach is a candidate for a separately validated implementation. Do not calculate observed post-hoc power using fitted paths. Do not delete indicators based on sample estimates alone.

## Workflow and methods

| Method | Status and limitations |
|---|---|
| Inverse square root | Implemented planning screen; not exact power |
| Gamma-exponential | Planned after formula and boundary validation |
| Model-specific Monte Carlo | Preferred planning and sensitivity; planned extension of existing simulation tools |
| Percentile, basic and BCa | Existing native intervals; assess coverage and failure rates; no automatic preference for BCa or basic |
| Jackknife deletion of independent units | Planned influence diagnostic; not automatic bias correction or independence test |
| PLSc ridge (Jung and Park) | Experimental candidate for common-factor targets; not equivalent to ridge regression on fixed PLS scores; validate corrected correlation matrix and penalty |
| Ridge on fixed scores | Separate predictive sensitivity candidate; different estimand, shrinkage bias, no naive OLS p-values |
| Randomization inference | Planned only for randomized assignments and explicitly tested null; permutations preserve blocks and whole plots; not generic permutation of fitted paths |
| Cluster bootstrap | Existing option for exchangeable clusters; few clusters may cause unreliable inference; design-aware stratified/cluster approaches planned |
| Wild cluster bootstrap / CR2 | Research only for suitable regression submodels; no general SEM guarantee; not implemented |
| Grouped repeated cross-validation | Planned; all preprocessing, estimation, tuning and feature selection inside training folds; no split within dependent unit |
| Bayesian CB-SEM with justified priors | Existing companion, sensitivity to priors and convergence mandatory; not Bayesian PLS-SEM |
| NCA, segmentation, MICOM/MGA, nonlinear and higher-order models | Increased complexity; defer or label exploratory if per-group power and stability inadequate |

For very few independent units, prioritize descriptive estimates and sensitivity, theory-prespecified simpler models or direct analyses based on the randomization. Never increase nominal N through synthetic observations, repeated measures or resampling. More bootstrap replicates decrease Monte Carlo error, not sampling error. Report effective independent units, number of clusters, cluster sizes, number of successful replications and reason for failure; evaluate sign alignment and interval coverage. Parametric bootstrap requires a defensible full data-generating model. Avoid data-driven stepwise pruning. Multiple imputation must preserve the experimental design and propagate uncertainty; no single imputation as if observed.

## Frozen design proposal

All data simulated and labelled. Stage 1 independent data: N = 20, 30, 50, 80, 100, 200; standardized focal effects 0, .15, .30, .50; loadings .60, .80, .90; predictor correlations .20, .60, .85; separately specified common-factor and composite targets. Start with one structural outcome and two predictors; add mediation, moderation and multi-group only in later strata. Stage 2 clustered plots: G = 4, 8, 12, 20, 40, cluster sizes 3 and 6, ICC .05 and .30; vary randomization unit and missingness. For block-randomized designs simulate treatment assignment within blocks, not exchangeable individual measurements. Compare resampling based on correct design and deliberately naive case resampling as a negative control. No full Cartesian grid required initially: predefine staged scenario IDs and add stress cases. Use reproducible seeds per scenario and repetition.

Use pilot 100 simulation repetitions to detect implementation failures, then at least 1000 for selected scenarios; report Monte Carlo SE sqrt(p*(1-p)/M) for coverage and rejection rates with explicit denominators. Target 95% intervals, power at scientifically relevant alternative, type I error under appropriate null, bias, RMSE, median interval width, nonconvergence, inadmissibility, sign flips, and rejection/coverage both conditional on successful fit and unconditional with failures separately counted. At nominal coverage .95 and M=1000 Monte Carlo SE is about .0069. Report predictive losses versus a training-only simple benchmark with grouped folds and out-of-sample observations. Use B=999 for debugging and B=1999/4999/9999 sensitivity for selected cases; no fixed B compensates for small N. Compare PLSc only on matching common-factor estimands; regularization tuning needs nested CV or fixed scientifically justified penalty and full refitting during resampling. Do not approve a method merely because it yields significance.

## Verified sources

- Kock, N.; Hadaya, P. (2018). Minimum sample size estimation in PLS-SEM: The inverse square root and gamma-exponential methods. Information Systems Journal 28, 227-261. https://doi.org/10.1111/isj.12131
- Goodhue, D. L.; Lewis, W.; Thompson, R. (2012). Does PLS Have Advantages for Small Sample Size or Non-Normal Data? MIS Quarterly. https://aisel.aisnet.org/misq/vol36/iss3/18/
- Aguirre-Urreta, M.; Rönkkö, M. (2015). Sample Size Determination and Statistical Power Analysis in PLS Using R: An Annotated Tutorial. https://aisel.aisnet.org/cais/vol36/iss1/3/
- Jung, S.; Park, J. (2018). Consistent Partial Least Squares Path Modeling via Regularization. Frontiers in Psychology 9, 174. https://doi.org/10.3389/fpsyg.2018.00174
- Aguirre-Urreta, M. I.; Rönkkö, M. (2018). Statistical Inference with PLSc Using Bootstrap Confidence Intervals. https://doi.org/10.25300/MISQ/2018/13587
- Streukens, S.; Leroi-Werelds, S. (2016). Bootstrapping and PLS-SEM: A step-by-step guide to get more out of your bootstrap results. European Management Journal 34, 618-632. https://ideas.repec.org/a/eee/eurman/v34y2016i6p618-632.html
- Deke, J. (2016 online). Design and Analysis Considerations for Cluster Randomized Controlled Trials That Have a Small Number of Clusters. https://doi.org/10.1177/0193841X16671680 . Evidence for trial designs, not direct validation of PLS-SEM.
- The wild bootstrap for few (treated) clusters. https://doi.org/10.1111/ectj.12107 . Regression context; no automatic transfer to PLS-SEM.

## Checkpoint 02B

`pls_mc_small_sample()` implements a generic prospective simulation driver with a user-defined estimand and interval procedure. It records every attempt, warning, error, seed, estimate and interval, reports bias, RMSE, conditional coverage and null exclusion, exact binomial Monte Carlo intervals, and worst/best case bounds treating invalid intervals as unresolved. The callback must explicitly reject nonconvergence or inadmissible fits; no automatic diagnosis of arbitrary backend objects is implied. Use identical scenario order and master seed for paired comparisons, and ensure the data generation is identical before any fitting randomness. These seeds are reproducibility identifiers, not formally independent parallel RNG streams. The driver is sequential.

`pls_ridge_structural()` implements the structural ridge equation for a supplied correlation matrix. It refuses materially indefinite matrices, reports singular solutions instead of silently repairing them, and makes no inferential or out-of-sample prediction claims. For a verified consistent correlation matrix this is a structural step toward regularized PLSc; the full measurement correction, backend extraction, penalty tuning and bootstrap remain unimplemented. No substitution of raw score correlations for corrected common-factor correlations is performed. The fixed penalty grid is illustrative. Validate penalty selection with independent or nested validation data, and propagate measurement uncertainty in any future inference.

`tools/small_sample_pilot.R` is a local pilot for single-indicator observed composites with independent Gaussian observations. It uses 24 scenarios and 100 attempted datasets per scenario with 199 bootstrap draws, deliberately too few for final coverage claims. This is a test of the framework, not a scientific assessment of latent multi-indicator or clustered models. Larger, design-specific simulation is pending. The gamma-exponential method and jackknife influence remain planned.

Additional reference: Morris, T. P.; White, I. R.; Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. Statistics in Medicine 38, 2074-2102. https://doi.org/10.1002/sim.8086

## Checkpoint 02C

`pls_jackknife()` implements native full-model delete-one-case or delete-one-cluster sensitivity. The original analysis sample, fitting options and parameter identities are retained; all measurement and structural estimation is repeated on each retained subset. Loading-vector alignment to the original fit resolves orientation changes before comparing paths, loadings and weights. Outputs preserve each deletion, original input row positions, warnings, errors, changes, strict sign reversals away from a user-defined numerical zero tolerance, and extrema among successful refits. No automatic deletion or inferential standard error is computed. Fewer than ten deletion units trigger a descriptive caution, not a sample-size cutoff; fewer than three units are refused for this interface. Unequal cluster sizes require care: deletion may alter the observed composition and target population. Case deletion must not be interpreted as independent-unit sensitivity if observations are dependent. No multiway or stratified jackknife is implemented.

Cluster regression literature motivates the diagnostic but does not establish inferential validity in PLS-PM: MacKinnon, J. G.; Nielsen, M. Ø.; Webb, M. D. (2023). Leverage, influence, and the jackknife in clustered regression models: Reliable inference using summclust. Stata Journal 23, 942-982. https://doi.org/10.1177/1536867X231212433. See also https://doi.org/10.1016/j.jeconom.2022.04.001.

### Roadmap for full regularized PLSc

1. Restrict initial integration to recursive first-order common-factor models. Record the exact cSEM version, disattenuation setting, measurement modes, convergence and admissibility; reject unsupported specifications.
2. Investigate documented `cSEM::fit(.object, .saturated=TRUE, .type_vcv="construct")` as a public extraction route (https://floschuberth.github.io/cSEM/reference/fit.html and https://search.r-project.org/CRAN/refmans/cSEM/help/fit.html). The saturated option returns the construct VCV without structural restrictions, possibly disattenuated. Verify actual correction and named construct order on installed versions. Do not infer disattenuation from a matrix alone. Compare against documented backend construct correlations and confirm lambda=0 against ordinary PLSc on admissible nonsingular cases.
3. Select penalties prospectively or via a nested validation design; distinguish parameter recovery from prediction. For clustered data, whole independent units must remain inside folds. Report selection rule, full penalty path, condition numbers, inadmissible matrices and failures. Do not automatically project invalid matrices.
4. Recompute measurement correction and structural coefficients on every resample; if tuning is part of the procedure, repeat it inside the resample. Validate bias, coverage and power separately. Compare factor and composite estimands only when theoretically compatible. No naive OLS significance tests for penalized estimates.
5. Only advertise a full estimator after the numerical gates pass. The existing structural sensitivity function remains separate. Gamma-exponential planning requires independent formula verification; the inverse square root screen and model-specific Monte Carlo are the current planning tools.

### Order of scientific implementation

High priority: measurement diagnostics with HTMT/HTMT2 intervals and appropriate reliability; direct/indirect/total effects with joint bootstrap; design-aware resampling and grouped prediction; small-sample Monte Carlo for multi-indicator and clustered designs. Medium: cSEM regularized PLSc integration after admissibility and extraction gates, CVPAT, MICOM/MGA, IPMA, conditional effects. Exploratory: NCA, Gaussian copula, segmentation and GSCA as separate methods, with strict capability and sample-size cautions. Bayesian CB-SEM remains a companion only. No new methods claimed validated by this checkpoint.

## Monte Carlo precision of bootstrap endpoints (07B)

Use `pls_boot_stability()` with predefined endpoint tolerances to compare nested
prefixes, and repeat with independent seeds. Percentile/basic rank bands describe
only numerical precision conditional on finite draws; BCa requires separate
between-run checks. See `BOOTSTRAP_STABILITY_2026.md` for design-specific cautions.
