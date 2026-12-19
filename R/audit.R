# Auditing -----------------------------------------------------------------

#' Audit a PLS-SEM specification or fitted model
#'
#' Runs automated specification and data checks (indicator counts, missing
#' data, sample size flags) and, for a native fit, estimation diagnostics
#' (convergence, loadings, reliability, HTMT and VIF), returning issues,
#' warnings and contextual notes. The audit flags points for judgement; it
#' does not delete indicators or certify the model.
#' @param x A `plssem_model` or `plssem_fit`.
#' @param data Optional data when auditing a specification.
#' @return A structured audit with issues, warnings and contextual notes.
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
#' pls_audit(m, data = d)
#' fit <- pls_fit(m, d, engine = "native")
#' pls_audit(fit)
#' @export
pls_audit <- function(x, data=NULL) {
  model<-if(inherits(x,"plssem_fit")) x$model else x
  if(!inherits(model,"plssem_model")) .pls_abort("x must be a plssem_model or plssem_fit.")
  if(is.null(data) && inherits(x,"plssem_fit")) data<-x$data
  issues<-character(); warnings<-character(); notes<-character()
  .pls_validate_model(model, data)
  cs<-model$measurement$constructs
  for(cst in cs){
    if(cst$type=="reflective" && length(cst$indicators)<2) warnings<-c(warnings,paste0(cst$name,": reflective construct has fewer than two indicators."))
    if(cst$type%in%c("composite","formative") && length(cst$indicators)<2) notes<-c(notes,paste0(cst$name,": single-indicator composite; justify its interpretation."))
  }
  if(!is.null(data)){
    man<-.pls_manifest_names(model); n<-nrow(data)
    n_complete <- sum(stats::complete.cases(data[,man,drop=FALSE]))
    notes <- c(notes, paste0("Input rows: ", n, "; complete manifest rows: ", n_complete,
                             ". Independent experimental units may be fewer; specify the sampling design."))
    if(n_complete<100) notes<-c(notes,"Fewer than 100 complete manifest rows is a descriptive flag, not a universal minimum. Evaluate prospective effect sizes, power, reliability, complexity and dependence; see pls_sample_size() and model-specific simulation.")
    miss<-colMeans(is.na(data[,man,drop=FALSE])); if(any(miss>0)) warnings<-c(warnings,paste0("Missing data present in ",sum(miss>0)," manifest variables; define the missing-data strategy before final inference."))
  }
  if(inherits(x,"plssem_fit") && x$engine=="native"){
    ma<-pls_measurement_assess(x); sa<-pls_structural_assess(x)
    if (!isTRUE(x$native$converged)) issues <- c(issues, "Native estimation did not converge; do not interpret provisional results as final.")
    prep <- x$native$preprocessing
    if (length(prep$rows_omitted)) warnings <- c(warnings, paste0(length(prep$rows_omitted), " rows omitted by complete-case analysis; selection bias is possible."))
    low<-ma$loadings[which(is.finite(ma$loadings$loading) & abs(ma$loadings$loading)<0.70),,drop=FALSE]
    if (any(!is.finite(ma$loadings$loading))) issues <- c(issues, "Undefined indicator loadings detected.")
    for (cst in Filter(function(z) z$type == "reflective", cs)) {
      ld <- ma$loadings$loading[ma$loadings$construct == cst$name]
      if (any(ld < 0, na.rm=TRUE) && any(ld > 0, na.rm=TRUE)) warnings <- c(warnings, paste0(cst$name, ": mixed loading signs; verify indicator orientation and coding before interpreting reliability."))
    }
    if (nrow(ma$reliability) && anyNA(ma$reliability[c("alpha", "rhoC", "AVE")])) notes <- c(notes, "Some reliability or AVE diagnostics are undefined; single-indicator measures do not identify internal consistency.")
    if (!is.null(ma$htmt) && anyNA(ma$htmt[upper.tri(ma$htmt)])) warnings <- c(warnings, "Some HTMT pairs are undefined; do not treat missing results as evidence of discriminant validity.")
    if (any(is.infinite(c(ma$formative_vif$VIF, sa$vif$VIF)))) issues <- c(issues, "Infinite diagnostic VIF indicates numerical collinearity.")
    if (anyNA(c(ma$formative_vif$VIF, sa$vif$VIF))) warnings <- c(warnings, "Some VIF values are undefined.")
    if (anyNA(sa$f2$f2)) notes <- c(notes, "Some fixed-score f2 values are undefined; inspect residual variance and model rank.")
    if(nrow(low)) notes<-c(notes,paste0(nrow(low)," loading(s) below |0.70|. Do not delete indicators automatically; inspect content validity, reliability, AVE and theoretical coverage."))
    if(nrow(ma$reliability) && any(ma$reliability$AVE<0.50,na.rm=TRUE)) warnings<-c(warnings,"At least one reflective construct has AVE below 0.50.")
    if(!is.null(ma$htmt) && any(ma$htmt[upper.tri(ma$htmt)]>0.90,na.rm=TRUE)) warnings<-c(warnings,"At least one HTMT value exceeds 0.90; inspect discriminant validity and bootstrap HTMT when available.")
    if(any(ma$formative_vif$VIF>5,na.rm=TRUE)) warnings<-c(warnings,"Measurement block VIF above 5 detected.")
    if(any(sa$vif$VIF>5,na.rm=TRUE)) warnings<-c(warnings,"Structural predictor VIF above 5 detected.")
    if(is.null(x$bootstrap)) notes<-c(notes,"No bootstrap object is attached. Final coefficient reporting should include user-selected resampling uncertainty when inferential claims are made.")
  }
  structure(list(issues=unique(issues),warnings=unique(warnings),notes=unique(notes),model=model$name),class="plssem_audit")
}

#' Print an audit
#'
#' Prints the issues, warnings and notes of a [pls_audit()] result.
#' @param x Audit object.
#' @param ... Unused.
#' @return `x`, invisibly.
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
#' print(pls_audit(fit))
#' @export
print.plssem_audit <- function(x, ...) {
  cat("<plsSEMflow audit>",x$model,"
")
  for(nm in c("issues","warnings","notes")){cat("
",toupper(nm),"
",sep="");v<-x[[nm]];if(!length(v))cat("  None detected by automated checks.
") else for(z in v)cat(" - ",z,"
",sep="")}
  invisible(x)
}
