# Alternative texts — image infographics (English)

Dense illustrated series of ten vertical infographics (1024 × 1536 px) in
English on the main functions and uses of plsSEMflow. Each infographic maps
the functions of one layer, with purpose, guidance on when to use each
function, and a minimal usage example. Coefficients, loadings and other
numbers in the illustrations are schematic and do not represent results
from a real analysis.

## 01_overview — Overview

Title "plsSEMflow — PLS-SEM for agronomy", subtitle "94 exported
functions · native base-R engine · MIT". Core workflow table with eight
functions: pls_data() validates and prepares the dataset; pls_model()
specifies the measurement and structural model; pls_reflective() /
pls_formative() declare the construct mode; pls_fit() estimates the PLS-PM
model; pls_assess() runs the full assessment battery; pls_bootstrap()
provides bootstrap inference; pls_predict() gives out-of-sample prediction;
pls_report() builds an auditable report bundle. Quick-start code:
fit <- pls_fit(model, data = soil_crop), then pls_assess(fit). Side boxes
summarise the assessment battery, why PLS-SEM fits agronomy, the typical
five-step workflow and the design principles (native base R, transparent
math, agronomy-aware, auditable by default).

## 02_measurement — Measurement model

Title "Measurement model", subtitle "Do the indicators measure each
construct well?". Function table: pls_measurement() (loadings, weights,
AVE, reliability), pls_measurement_assess() (HTMT and discriminant
validity), pls_measurement_interpret() (plain-language reading),
pls_formative() (formative indicators, VIF), pls_higher_order()
(second-order constructs), pls_cta() (CTA-PLS vanishing tetrads) and
pls_ordinal() (ordinal indicators), each with what it returns and when to
use it. Thresholds box: loadings ≥ 0.708, AVE ≥ 0.50, HTMT < 0.85.
Minimal workflow: pls_measurement_assess(fit). Boxes on how to read the
output (strong, borderline, revise), the assessment sequence, common
decisions and a reporting checklist.

## 03_structural_bootstrap_effects — Structural model, bootstrap and effects

Title "Structural model, bootstrap and effects", subtitle "Paths with
honest uncertainty". Function table with nine functions: pls_structural()
(path coefficients, R², f²), pls_bootstrap() (percentile and BCa
intervals), pls_boot_ci() (interval extraction), pls_effects() (direct,
indirect and total effects), pls_mediation(), pls_moderation() /
pls_moderation_test() (interactions), pls_conditional_mediation()
(moderated mediation index), pls_nonlinear_effects() (quadratic and
nonlinear terms) and pls_jackknife() (stability). Illustrative path
diagram X → M → Y with direct, indirect and total effects. Minimal
workflow: boot <- pls_bootstrap(fit, R = 5000), then pls_effects(fit,
boot). Boxes on how the bootstrap works, reading effects, interpretation
benchmarks for R², f² and β, and a reporting checklist.

## 04_diagnostic_layer — Diagnostic layer 0.2.0

Title "Diagnostic layer 0.2.0", subtitle "Robustness before conclusions".
Function table with the eight diagnostic functions: pls_nca() (necessary
condition analysis, bottleneck), pls_cipma() (must-have vs should-have
priorities), pls_cta() (reflective or formative tetrad test),
pls_fit_test() (bootstrap global fit SRMR/dULS/dG), pls_cmb() (common
method bias checks), pls_missing() (audit, EM and MI-bootstrap),
pls_model_select() (BIC/GM, Akaike, CVPAT selection) and pls_audit()
(15-item evidence checklist), each with the question it answers, key
outputs and when to use it. Example code: pls_nca(fit, target = 'YIELD')
and pls_audit(fit). Recommended five-step sequence and guidance on reading
the audit (pass, warn, fail/missing).

## 05_prediction — Out-of-sample prediction

Title "Out-of-sample prediction", subtitle "Does the model predict new
plots?". Function table: pls_predict() (PLSpredict, Q² predict, RMSE vs
LM), pls_cvpat() (predictive ability test vs benchmark),
pls_model_select() (BIC/GM and Akaike weights), pls_preprocess_split()
(train/test splitting by design), pls_validation_case() (worked validation
case) and pls_simulate() (known-truth simulation data). Reading rule:
Q² predict > 0 beats the mean, lower RMSE wins, report PLSpredict and
CVPAT together. Recommended workflow from defining the prediction unit to
reporting both tests, minimal R calls, and a reporting checklist.

## 06_multigroup_invariance — Multigroup and invariance

Title "Multigroup and invariance", subtitle "Do irrigated and rainfed
systems respond alike?". Function table: pls_micom() (measurement
invariance, 3 steps), pls_mga() (multigroup path comparison),
pls_mga_uncertainty() (permutation uncertainty), pls_heterogeneity()
(unobserved heterogeneity), pls_cluster() (segment discovery), pls_rebus()
(REBUS-PLS segmentation) and pls_mgd() (multigroup diagnostics). MICOM
three-step invariance gate (configural, compositional, equality of
composite means and variances), how to read a group difference, diagnostics
to report per group and common pitfalls. Minimal workflow:
pls_micom(fit, group = 'irrigation') first, then
pls_mga(fit, group = 'irrigation'). Motto: invariance first, group
differences second.

## 07_small_samples_design — Small samples and design

Title "Small samples and design", subtitle "How many blocks are enough to
conclude?". Function table: pls_sample_size() (minimum sample size
guidance), pls_mc_small_sample() (Monte Carlo power simulation),
pls_design_audit() (design-aware audit of blocks/units),
pls_aggregate_units() (aggregate to the experimental unit),
pls_preprocess_audit() (data and design preflight), pls_ridge_structural()
(ridge stabilisation, small n) and pls_boot_stability() (bootstrap
stability checks). Why small n is risky, a simple logic to decide (define
the experimental unit, set effect/power/alpha, simulate and compare n,
audit and document) and what "enough" looks like. Example:
pls_sample_size(effect = 0.30, power = 0.80) and
pls_mc_small_sample(n = c(24, 48, 96)). Motto: design before data, power
by simulation, never pseudoreplicate seeds as units.

## 08_ipma_decisions — IPMA and management decisions

Title "IPMA and management decisions", subtitle "Where to invest first?".
Function table: pls_ipma() (importance-performance map analysis),
pls_ipma_table() (IPMA results table), pls_cipma() (combined IPMA with
necessity, NCA), pls_nca() (bottleneck levels for the target),
pls_effects() (total effects behind importance), pls_scores() (construct
scores rescaled 0–100) and pls_conditional_interpret() (conditional reading
guide). Illustrative importance-performance map with four quadrants (keep
up, focus here, lower priority, possible overkill). Reading rule: high
importance plus low performance is the priority; must-have before
should-have. Example: pls_ipma(fit, target = 'YIELD') and
pls_cipma(fit, target = 'YIELD').

## 09_engines_interoperability — Engines and interoperability

Title "Engines and interoperability", subtitle "One workflow, several
validated engines". Function table: pls_backend_object() (convert to/from
engine objects), pls_backend_assess() (assessment via external engine),
pls_backend_table() (harmonised result tables), pls_backend_interval()
(intervals across engines), pls_compare_engines() (native vs
cSEM/seminr/lavaan), pls_validate_cross_engine() (cross-engine validation),
pls_csem_assess() (cSEM assessment route) and pls_export_external() /
pls_import_external() (exchange models). GPL engines stay optional via
Suggests and requireNamespace(), with no GPL code copied into the MIT
package. Flow diagram: plsSEMflow model, backend adapter, external engine,
harmonised output; the illustrative fit line in that diagram is schematic.
Example: pls_compare_engines(fit) and pls_validate_cross_engine(fit).

## 10_reporting — Reporting for publication

Title "Reporting for publication", subtitle "From analysis to the journal
table". Function table: pls_publication_table() (journal-ready result
tables), pls_table() / pls_table_advanced() (tidy result tables),
pls_format_table() (formatting and rounding rules), pls_publication_plot()
(publication figures), pls_path_diagram() (annotated path diagram),
pls_save_plot() (save with alt-text sidecar), pls_audit() (15-item
reporting checklist) and pls_report() (reproducible report bundle). What to
report always: seed and bootstrap R, CI method and level, software
versions, sample and missing-data handling, limitations. Example:
pls_publication_table(fit, boot) and pls_audit(fit). What reviewers look
for and common pitfalls to avoid.
