# Backend diagnostic scope

Reviewed 2026-12-16. External results are not certified in R.

- Common input diagnostics: raw alpha, absolute-correlation HTMT, strictly
  positive-correlation HTMT2, Mode B composite indicator VIF. Complete finite
  numeric inputs only; engine row inclusion is unverified. Mode B is an
  estimation scheme, not proof of formative measurement.
- Backend-specific objects: cSEM assess (common factors only), seminr summary,
  plspm unidim and inner_summary. No common rhoC, AVE, Fornell-Larcker or f2
  synthesized from differently defined latent correlations. plssem raw assessment
  extraction is pending.
- Effects: products and sums on each recursive directed route, preserving the
  original coefficient scales and signs. No inferred causal effect or mediation
  class. Effects intervals for external engines pending.
- cSEM infer: percentile/basic path intervals only; exact fit provenance from
  newly generated bootstrap, version match, already resampled object, strict
  named keys and two ordered bounds. R is requested, not valid replicate count.
  Backend inadmissibility policy and actual successful counts need local checks.
  No cluster inference, external sign alignment, BCa or simultaneous intervals.

Official documentation inspected:

- https://floschuberth.github.io/cSEM/reference/assess.html
- https://floschuberth.github.io/cSEM/reference/infer.html
- https://cran.r-project.org/web/packages/seminr/vignettes/SEMinR.html

These are API references, not evidence of successful execution or numerical
validation. For small samples assess sensitivity, design and coverage separately.
