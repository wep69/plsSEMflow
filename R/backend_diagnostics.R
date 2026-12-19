# Input-data diagnostics must not be presented as the engine's estimation sample.
.pls_backend_input_diagnostics <- function(fit, component) {
  cs <- fit$model$measurement$constructs
  vars <- .pls_manifest_names(fit$model)
  d <- if (identical(fit$engine,"native")) fit$native$data_used else fit$data
  if (!is.data.frame(d) || !all(vars %in% names(d)) ||
      !all(vapply(d[vars],is.numeric,logical(1))) || nrow(d)<3L ||
      any(!is.finite(as.matrix(d[vars]))))
    .pls_abort("Diagnostics require complete finite numeric input indicators; no implicit omission or imputation.")
  if (any(vapply(d[vars],stats::sd,numeric(1))<=0))
    .pls_abort("Input indicators must have positive variance.")
  refl <- Filter(function(x) x$type=="reflective",cs)
  blocks <- stats::setNames(lapply(refl, `[[`, "indicators"),vapply(refl,`[[`,character(1),"name"))
  if (component %in% c("htmt","htmt2")) {
    H <- if(length(blocks)<2L) NULL else if(component=="htmt") .pls_htmt(d,blocks) else .pls_htmt2(d,blocks)
    out <- .pls_measure_pairs(H,toupper(component))
  } else if(component=="alpha") {
    out <- data.frame(construct=names(blocks) %||% character(), alpha=vapply(blocks,function(x) .pls_alpha(d[,x,drop=FALSE]),numeric(1)),row.names=NULL)
  } else {
    formative <- Filter(function(x) x$type=="composite" && x$mode=="B",cs)
    out <- data.frame(construct=character(),indicator=character(),VIF=numeric())
    for (cst in formative) out <- rbind(out,data.frame(construct=cst$name,indicator=cst$indicators,VIF=.pls_diagnostic_vif(d[,cst$indicators,drop=FALSE])))
  }
  out$n_input <- rep(nrow(d),nrow(out))
  out$sample_basis <- rep(if(fit$engine=="native") "native estimation sample" else "supplied input; engine row inclusion unverified",nrow(out))
  out
}

.pls_backend_effect_points <- function(fit) {
  p <- .pls_backend_point(fit,"paths")
  if(any(!is.finite(p$estimate))) .pls_abort("Nonfinite structural coefficients.")
  routes <- .pls_effect_routes(p,10000L)
  out <- data.frame(from=character(),to=character(),effect=character(),path=character(),estimate=numeric())
  pairs <- unique(p[,c("from","to"),drop=FALSE])
  if(length(routes)) pairs <- unique(data.frame(from=vapply(routes,`[[`,character(1),"from"),to=vapply(routes,`[[`,character(1),"to")))
  for(k in seq_len(nrow(pairs))) {
    a <- pairs$from[k]; b <- pairs$to[k]
    rr <- Filter(function(x) x$from==a && x$to==b,routes)
    est <- vapply(rr,function(x) prod(p$estimate[x$edges]),numeric(1))
    direct <- lengths(lapply(rr,`[[`,"edges"))==1L
    if(any(!is.finite(est)) || !is.finite(sum(est)) || !is.finite(sum(est[!direct]))) .pls_abort("Nonfinite derived effects.")
    out <- rbind(out,data.frame(from=a,to=b,effect=ifelse(direct,"direct","specific_indirect"),path=vapply(rr,function(x) paste(x$nodes,collapse=" -> "),character(1)),estimate=est))
    if(any(!direct)) out <- rbind(out,data.frame(from=a,to=b,effect="total_indirect",path="",estimate=sum(est[!direct])))
    out <- rbind(out,data.frame(from=a,to=b,effect="total",path="",estimate=sum(est)))
  }
  out
}

#' Assess external models without conflating estimands
#'
#' Collects input-data diagnostics (alpha, HTMT, HTMT2, Mode B VIF and
#' path-product effects) plus the backend's own assessment, keeping the
#' definitions of each engine separate. Works with a native fit as well as
#' with external-backend fits.
#' @param fit A single continuous first-order recursive fit.
#' @return A list with input-based alpha, HTMT, HTMT2, Mode B indicator VIF,
#'   path-product effects, native engine assessment (where supported), and metadata.
#' @details Input-based diagnostics describe the supplied complete data, not
#'   a verified external estimation sample. HTMT uses absolute correlations;
#'   HTMT2 requires strictly positive correlations. Alpha uses raw indicators.
#'   Backend assessments preserve original formats and definitions. No common
#'   rhoC, AVE, Fornell-Larcker, f2 or score correlation is synthesized for external
#'   models. Derived effects assume compatible linear path scales. No causal
#'   interpretation, automatic resampling or mediation classification.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'   ),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#' )
#' fit <- pls_fit(m, d, engine = "native")
#' a <- pls_backend_assess(fit)
#' names(a)
#' a$alpha
#' a$htmt
#' @export
pls_backend_assess <- function(fit) {
  .pls_backend_guard(fit)
  point <- lapply(c("alpha","htmt","htmt2","formative_vif","effects"),function(z) pls_backend_table(fit,z))
  names(point) <- c("alpha","htmt","htmt2","formative_vif","effects")
  raw <- switch(fit$engine,
    native=list(measurement=pls_measurement_assess(fit),structural=pls_structural_assess(fit)),
    cSEM={.pls_require("cSEM"); cSEM::assess(fit$backend,.only_common_factors=TRUE)},
    seminr={.pls_require("seminr"); summary(fit$backend)},
    plspm=list(unidimensionality=fit$backend$unidim,inner_summary=fit$backend$inner_summary),
    plssem=NULL)
  c(point,list(backend_assessment=raw,settings=list(engine=fit$engine,estimator=fit$estimator,
    backend_version=fit$audit$backend_version,raw_available=!is.null(raw),
    caution="Engine-specific diagnostic definitions; no equivalence or sample mapping certified. Verify measurement, admissibility and independent units.")))
}

# cSEM infer matrices have two rows for one alpha; enforce named L/U rows and keys.
.pls_csem_interval_cells <- function(inf, p, method) {
  a <- inf$Path_estimates
  keys <- paste0(p$to,"~",p$from)
  ci <- a[[method]]
  if(!is.matrix(ci) || nrow(ci)!=2L || is.null(rownames(ci)) ||
     !grepl("L$",rownames(ci)[1]) || !grepl("U$",rownames(ci)[2]) || is.null(colnames(ci)))
    .pls_abort("Unsupported cSEM confidence interval schema.")
  nm <- gsub("[[:space:]]+","",colnames(ci))
  if(!is.numeric(ci)) .pls_abort("Unsupported cSEM confidence interval schema.")
  sd <- a$sd
  out <- p
  out$boot_se <- .pls_backend_key_values(gsub("[[:space:]]+","",names(sd)),sd,keys)
  out$conf_low <- .pls_backend_key_values(nm,ci[1,],keys)
  out$conf_high <- .pls_backend_key_values(nm,ci[2,],keys)
  bad <- !is.finite(out$conf_low) | !is.finite(out$conf_high) | out$conf_low>out$conf_high
  out$conf_low[bad] <- out$conf_high[bad] <- NA_real_
  out$boot_se[!is.finite(out$boot_se) | out$boot_se<0] <- NA_real_
  out
}

.pls_csem_reference <- function(fit) list(model=fit$model,data=fit$data,estimator=fit$estimator,backend=fit$backend,version=fit$audit$backend_version)

#' Extract cSEM bootstrap path intervals with provenance
#'
#' Extracts marginal bootstrap intervals for the structural paths from a
#' cSEM bootstrap created by [pls_bootstrap()] from the exact same fit,
#' verifying provenance before reading the backend intervals.
#' @param fit Single cSEM fit of a continuous first-order recursive model.
#' @param boot cSEM bootstrap created by pls_bootstrap from the exact fit,
#'   version 0.1.0.9021 or later.
#' @return Path table with backend standard errors, marginal intervals, and
#'   requested R, method and level. Valid replication counts are unknown (NA).
#' @details Uses cSEM infer for percentile or basic intervals only. BCa and
#'   other engines require backend-specific inference. No coverage or admissibility
#'   guarantee, sign alignment between engines, or inferred successful draw count.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   fit_csem <- pls_fit(m, d, engine = "cSEM")
#'   boot <- pls_bootstrap(fit_csem, R = 49, seed = 1)
#'   pls_backend_interval(fit_csem, boot)
#' }
#' @export
pls_backend_interval <- function(fit,boot) {
  .pls_backend_guard(fit)
  if(!identical(fit$engine,"cSEM") || !inherits(boot,"plssem_bootstrap") ||
     !identical(boot$engine,"cSEM") || is.null(boot$reference) ||
     !identical(boot$reference,.pls_csem_reference(fit)))
    .pls_abort("cSEM bootstrap provenance mismatch or missing; regenerate from this exact fit.")
  if(!inherits(boot$backend,"cSEMResults_resampled")) .pls_abort("Expected an already resampled cSEM result.")
  if(!boot$interval %in% c("percentile","basic")) .pls_abort("Unified cSEM intervals support percentile and basic only.")
  .pls_require("cSEM")
  if(!identical(as.character(utils::packageVersion("cSEM")),fit$audit$backend_version)) .pls_abort("cSEM version changed; refit before inference.")
  if(!is.numeric(boot$level) || length(boot$level)!=1L || !is.finite(boot$level) || boot$level<=0 || boot$level>=1) .pls_abort("Invalid bootstrap confidence level.")
  method <- paste0("CI_",boot$interval)
  inf <- cSEM::infer(boot$backend,.quantity=c("sd",method),.alpha=1-boot$level)
  out <- .pls_csem_interval_cells(inf,.pls_backend_point(fit,"paths"),method)
  out$R <- rep(boot$R,nrow(out)); out$n_valid <- rep(NA_integer_,nrow(out)); out$valid_fraction <- rep(NA_real_,nrow(out))
  out$CI_method <- rep(boot$interval,nrow(out)); out$level <- rep(boot$level,nrow(out))
  attr(out,"backend_source") <- list(engine="cSEM",version=fit$audit$backend_version,estimator=fit$estimator,R=boot$R,level=boot$level,interval=boot$interval,seed=boot$seed,unit="case",validation="runtime pending; backend valid count unknown")
  .pls_warn("cSEM intervals: successful draw counts and coverage are not verified; assess admissibility and independent units.")
  out
}
