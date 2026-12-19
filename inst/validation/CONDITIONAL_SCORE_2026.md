# Conditional score sensitivity and prediction

## Scientific scope

Becker, J.-M., Ringle, C. M., and Sarstedt, M. (2018). Estimating moderating effects in PLS-SEM and PLSc-SEM: Interaction term generation and data treatment. Journal of Applied Structural Equation Modeling, 2(2), 1-21. https://epub.ub.uni-muenchen.de/96102/1/JASEMv22_Becker-et-al.2018.pdf

SmartPLS, Moderation Analysis, https://smartpls.com/documentation/algorithms-and-techniques/extended-relationships/moderation/ (consulted 2026-12-16).

SmartPLS, PLSpredict, https://smartpls.com/documentation/algorithms-and-techniques/prediction-and-segmentation/predict/ (consulted 2026-12-16).

cSEM, predict documentation, https://search.r-project.org/CRAN/refmans/cSEM/html/predict.html (consulted 2026-12-16).

The new conditional regression is only a fixed-score sensitivity analysis, not a full two-stage estimator with propagated measurement uncertainty. The interaction model includes both main effects. The derivative is b_x + b_xz*z; the quadratic/cubic derivative is b_x + 2*b_x2*x + 3*b_x3*x^2 (last term only for cubic). Controls are held at their observed means. No automatic variable selection. Default moderator values are quartiles, not arbitrary out-of-range standard deviations. Joint support flags are based on the convex hull of the predictor and moderator; they do not assess conditional support of controls or data density.

Fixed-score case/cluster bootstrap resamples complete units. The 20-draw and 90% guards are computational checks, not guarantees of valid inference. Pointwise marginal intervals are conditional on scores and finite draws, not simultaneous bands or prediction intervals. For small samples, retain a parsimonious prespecified model and assess sensitivity and prospective power. Neither categorical moderation nor full moderated mediation is implemented here.

Native Q2_score uses pooled held-out squared errors relative to training means, on fold-specific standardized score scales. It is not indicator-level Q2_predict, blindfolding, or independent external validation. Observed direct antecedents are used, including endogenous antecedents, so predictions are conditional rather than end-to-end forecasts. Fold assignment keeps identified clusters together. Unit counts, row assignment, seed and benchmark availability are retained. Errors are row-weighted when pooled; unequal cluster sizes can influence the metric. Failed native training fits stop the workflow; rank-deficient or saturated linear benchmarks return NA without suppressing native predictions. Repeated folds are not independent replications. Full indicator-level prediction and CVPAT integration remain pending.
