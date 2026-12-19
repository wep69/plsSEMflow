# Preprocessing and missing-data protocol

Version 0.1.0.9024. Runtime validation pending.

1. Declare the observational and experimental units and generate persistent IDs
   before partitioning. Inspect units lost wholly or partly, patterns of missing
   indicators, infinities, constant indicators, category counts and raw scales
   with `pls_preprocess_audit()`. Numeric ordinal codes must be declared.
2. Missingness patterns alone do not establish MCAR (missing completely at
   random), MAR (missing at random) or MNAR (missing not at random). The
   complete-case estimand can differ from the full-population estimand. Do not
   use a universal percentage threshold to justify deletion. Investigate
   measurement failures, treatment-dependent missingness and sensitivity.
3. In the native fit, `na_action="complete"` remains the historical default;
   use `na_action="fail"` for a strict workflow. Infinities are refused even
   when the same row has a missing value. No implicit imputation or categorical
   recoding. Standardization uses arithmetic means and sample standard
   deviations on the retained analysis data. Numeric coding does not establish
   that a variable is continuous. Record units and coding separately.
4. For external prediction, define train and assessment rows first and use
   `pls_preprocess_split()` (default fail; explicit complete-case alternative).
   Declared cluster overlap is checked before omission. Train centers and
   sample SDs alone define diagnostic transformed test values. Use retained raw
   data to fit; the native engine standardizes itself. Test data never select
   transformations, indicators, model or hyperparameters. `pls_predict()`
   estimates model weights and scales within training folds of the original
   complete-case sample; this is conditional on that selection, not an
   assessment of missing-data recovery. Repeated folds are dependent. The split
   does not itself verify randomization, temporal ordering or independence.
5. The current plssem 0.2.0 documentation describes `missing="listwise"`,
   `"mean"` (mean/median/mode according to indicator type), and `"kNN"`.
   Pass the desired supported argument explicitly through `pls_fit()` or
   `pls_ordinal()` with the optional backend. These are backend options; no
   local R execution or equivalence check has been performed. Inspect actual
   rows, levels, estimated correlations, settings and bootstrap handling.
   Single imputation generally does not propagate missing-data uncertainty.
6. Multiple imputation, EM-based methods, inverse-probability weighting and
   sensitivity to MNAR are candidates for future separately validated workflows.
   Do not pool PLS estimates naively without common orientation/estimand and
   appropriate within-/between-imputation uncertainty. For prediction, learn
   imputation only on training data, within each inner/outer fold as applicable;
   do not impute test outcomes for performance scoring. No such native pipeline
   is implemented. Small N and sparse categories amplify instability; inspect
   retained independent units and use model-specific simulation. A count below
   five in a category is a descriptive warning, not a deletion criterion.

## Sources verified 2026-12-16

- Liu, Y.; Chin, W. W.; Cheah, J.-H.; Hair, J. F.; Lyu, C. (2025).
  Tackling missing data in PLS-SEM: strategies and insights for business research.
  Journal of Business Research, 201, 115739.
  https://doi.org/10.1016/j.jbusres.2025.115739
- plssem 0.2.0 reference manual and package index:
  https://cran.r-project.org/web/packages/plssem/refman/plssem.html
  https://cran.r-project.org/package=plssem

The study-specific simulation findings do not justify universal thresholds.
