# Experimental units and dependence in agronomic PLS-SEM

## Design first

Identify the unit of treatment assignment for each hypothesis and the target
population. Observational rows, plants, subsamples, repeated dates, spatial
points, plots, whole plots and blocks need not be independent replicates.
For example, 30 plots with five measurements give 150 rows and 30 plot IDs,
not necessarily 30 independent sampling units. Randomization and the covariance
structure determine valid inference; PLS-PM does not model these by default.

| Design | Appropriate starting point | Limitation |
|---|---|---|
| Completely randomized plots | Plot as unit if independently assigned and sampled | Subsamples are not treatment replicates |
| Randomized complete blocks | Plot unit and explicit block structure; block resampling only for an exchangeable block target | Ordinary case bootstrap does not preserve restricted randomization |
| Split or split-split plots | Define whole plot, subplot and sub-subplot separately for each effect | One cluster bootstrap cannot reproduce every error stratum |
| Repeated time or spatial measurements | Keep the complete plot in a group for new-plot prediction; time or spatial blocking for relevant extrapolation | Grouped resampling is not an AR, spatial or mixed model |
| Greenhouse benches, farms or sites | Consider the assignment unit and shared environment | Few clusters require cautious inference and simulation |

## Workflow

1. Audit the actual data before fitting using `pls_design_audit()`. Compound
   keys protect against repeated plot labels within blocks. `n_units` counts
   declared units; `n_groups` counts declared resampling groups. Neither
   verifies independence. `replication` reports observed counts per treatment
   combination, not degrees of freedom or effective sample size.
2. Inspect duplicate occasion keys, changing treatment or block labels,
   unequal observations and replication. Correct errors only after checking
   the original field records; legitimate technical subsamples can be encoded
   by a distinct occasion/subsample key. No silent deletion or imputation.
3. For the native fit use `audit$data`; if case deletion is allowed, recheck
   the retained rows using the original input columns and
   `fit$native$preprocessing$rows_used`. The grouping keys are local numeric
   labels: create them before splitting, not independently for train and test;
   use persistent original globally unique identifiers for new external data.
4. If justified, pass `unit="cluster", cluster=".pls_cluster"` to
   `pls_bootstrap()` and `cluster=".pls_cluster"` to `pls_predict()`.
   The user must choose this explicitly; the ordinary default is unchanged.
   `pls_jackknife()` can use the same grouping. Do not use a single grouping to
   claim valid inference for multiple assignment levels, cross-classified or
   serial/spatial dependence. Row-weighted estimates remain row-weighted.
5. If the scientific question is association between means over a common
   observation window, use `pls_aggregate_units(..., acknowledge=TRUE)`.
   The function retains constant design metadata and unit/cluster IDs, counts
   contributing observations, and refuses missing/nonfinite indicators,
   varying treatment/block and duplicated declared occasions. Arithmetic means
   weight observations equally within unit; unequal timing/precision and
   informative observation frequency require scientific assessment. This changes
   both the estimand and weighting relative to the unaggregated fit.
6. For longitudinal or within/between decomposition, treatment-level random
   effects or crossed dependency, specify a specialist multilevel SEM or
   a model matching the randomization; do not encode numeric block IDs as
   continuous predictors. Treatment can enter as a scientifically justified
   exogenous observed predictor or coded contrast, not a latent reflective
   factor merely because an ID is present. Do not select covariates based on
   significance or claim causal effects from observational paths.

## Small samples

Report the number of units for each hypothesis and the number of resampling
clusters, not only the row count. The warning for fewer than 20 declared groups
is a pragmatic screening threshold, not a calibrated minimum. More bootstrap
replications reduce simulation error, not low independent information. Use
prospective effect scenarios (`pls_sample_size()`), model-specific simulations
(`pls_mc_small_sample()`), sensitivity (`pls_jackknife()`) and stability
(`pls_boot_stability()`). With few blocks, stratified or restricted resampling,
randomization inference and specialist multilevel approaches need separate
methodological and runtime validation; no implementation is claimed here.

## References

Hurlbert, S. H. (1984). Pseudoreplication and the design of ecological field
experiments. Ecological Monographs, 54(2), 187-211.
https://doi.org/10.2307/1942661

Roberts, D. R., et al. (2017). Cross-validation strategies for data with temporal,
spatial, hierarchical, or phylogenetic structure. Ecography, 40(8), 913-929.
https://doi.org/10.1111/ecog.02881
