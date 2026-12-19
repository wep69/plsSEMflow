# Advanced workflows -------------------------------------------------------

#' Fit a multilevel PLS-SEM model using plssem
#'
#' Fits a model with random effects declared in `plssem` syntax, for
#' observations nested in clusters such as farms within municipalities.
#'
#' @param syntax Model syntax accepted by `plssem::pls()`, including random effects.
#' @param data Data frame.
#' @param bootstrap Bootstrap in the backend.
#' @param R User-selected number of bootstrap replications.
#' @param ordered Optional ordered indicators.
#' @param ... Additional arguments.
#' @return A backend object wrapped in `plssem_advanced_fit`.
#' @examples
#' if (requireNamespace("plssem", quietly = TRUE)) {
#'   ml <- pls_data("multilevel_farms")
#'   syntax_ml <- paste(
#'     "SOIL =~ soil_om + aggregate_stability + infiltration",
#'     "MGT =~ management_planning + input_timing + records_quality",
#'     "VIGOR =~ ndvi + lai + spad",
#'     "PROD =~ grain_yield + profitability + yield_stability",
#'     "MGT ~ SOIL + (1 | municipality)",
#'     "VIGOR ~ SOIL + MGT + (1 | municipality)",
#'     "PROD ~ SOIL + MGT + VIGOR + (1 | municipality)", sep = "\n")
#'   fit_ml <- pls_multilevel(syntax_ml, ml, bootstrap = FALSE)
#'   fit_ml$type
#' }
#' @export
pls_multilevel <- function(syntax, data, bootstrap=TRUE, R=999L, ordered=NULL, ...) {
  .pls_require("plssem", "for multilevel PLS-SEM.")
  obj<-plssem::pls(syntax,data=data,bootstrap=bootstrap,boot.R=as.integer(R),ordered=ordered,...)
  structure(list(engine="plssem",type="multilevel",backend=obj,syntax=syntax,R=R),class="plssem_advanced_fit")
}

#' Fit an ordinal PLS/PLSc model using plssem
#'
#' Fits a model whose declared indicators are ordinal, using the optional
#' `plssem` backend. Declared columns are checked but never recoded.
#'
#' @param syntax Model syntax accepted by `plssem::pls()`.
#' @param data Data frame with unique column names.
#' @param ordered Names of the ordinal indicator columns in `data`.
#' @param bootstrap Bootstrap in the backend.
#' @param R User-selected number of bootstrap replications.
#' @param ... Additional arguments passed to `plssem::pls()`.
#' @return A wrapped advanced fit.
#' @examples
#' if (requireNamespace("plssem", quietly = TRUE)) {
#'   osh <- pls_data("ordinal_soil_health")
#'   syntax_osh <- paste(
#'     "SOIL =~ soil1 + soil2 + soil3 + soil4",
#'     "ROOT =~ root1 + root2 + root3",
#'     "RESIL =~ resil1 + resil2 + resil3",
#'     "YSTAB =~ ystab1 + ystab2 + ystab3",
#'     "ROOT ~ SOIL",
#'     "RESIL ~ SOIL + ROOT",
#'     "YSTAB ~ SOIL + RESIL", sep = "\n")
#'   ordered_osh <- setdiff(names(osh), c("id", "production_system"))
#'   fit_osh <- pls_ordinal(syntax_osh, osh, ordered = ordered_osh,
#'                          bootstrap = FALSE)
#'   fit_osh$type
#' }
#' @export
pls_ordinal <- function(syntax, data, ordered = character(0), bootstrap=TRUE, R=999L, ...) {
  .pls_require("plssem", "for ordinal PLS-SEM.")
  if (!is.data.frame(data) || anyNA(names(data)) || anyDuplicated(names(data))) .pls_abort("Expected a data frame with unique column names.")
  if (!is.character(ordered) || anyNA(ordered) || anyDuplicated(ordered) || !all(ordered %in% names(data))) {
    .pls_abort("ordered must identify unique data columns.")
  }
  if (!length(ordered)) .pls_warn("No ordinal indicators explicitly declared; verify the backend specification and pass ordered names.")
  if (length(ordered) && any(vapply(data[ordered], function(z) length(unique(z[!is.na(z)]))<2L, logical(1))))
    .pls_abort("Declared ordinal indicators need at least two observed categories.")
  obj<-plssem::pls(syntax,data=data,bootstrap=bootstrap,boot.R=as.integer(R),ordered=ordered,...)
  structure(list(engine="plssem",type="ordinal",backend=obj,syntax=syntax,R=R,ordered=ordered),class="plssem_advanced_fit")
}

#' Bayesian covariance-based SEM companion analysis
#'
#' Translates a reflective model to a Bayesian covariance-based SEM fitted
#' with `blavaan`, as a companion sensitivity analysis.
#'
#' @param model A `plssem_model` containing only reflective constructs.
#' @param data Data frame.
#' @param ... Passed to `blavaan::bsem()`.
#' @return A Bayesian companion fit. This is explicitly not labeled Bayesian PLS-SEM.
#' @examples
#' \dontrun{
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' # MCMC sampling is too slow for automated checks; run manually.
#' bayes <- pls_bayes_compare(m, d, burnin = 1000, sample = 5000)
#' bayes$type
#' }
#' @export
pls_bayes_compare <- function(model, data, ...) {
  .pls_require("blavaan", "for Bayesian covariance-based SEM companion analysis.")
  cs<-model$measurement$constructs
  if(any(vapply(cs,function(x)x$type!="reflective",logical(1)))) .pls_abort("Bayesian companion conversion currently requires reflective/common-factor constructs only.")
  syntax<-pls_syntax(model)
  # cSEM composite operator is absent because all constructs are reflective here.
  obj<-blavaan::bsem(model=syntax,data=data,...)
  structure(list(engine="blavaan",type="Bayesian CB-SEM companion",backend=obj,syntax=syntax),class="plssem_advanced_fit")
}

#' Compare engines on a common model
#'
#' Attempts each requested engine on the same model and data, recording
#' failures instead of stopping, and aligns path estimates to a reference.
#'
#' @param model Model specification.
#' @param data Data frame.
#' @param engines Engines to attempt.
#' @param estimator Estimator.
#' @param min_alignment Minimum absolute loading-vector cosine for sign alignment.
#' @return Fits, status, original and aligned path estimates, and orientation diagnostics.
#' @details Absolute differences use aligned estimates; raw differences are separate.
#'   Equal values do not establish equivalent estimands or measurement invariance.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' # Unavailable engines are recorded in the status table, not fatal.
#' cmp <- pls_compare_engines(m, d, engines = c("native", "cSEM"))
#' cmp$status
#' @export
pls_compare_engines <- function(model, data, engines=c("native","cSEM"), estimator="PLS", min_alignment=.8) {
  .pls_check_comparison_controls(min_alignment)
  if(!is.character(engines)||!length(engines)||anyNA(engines)||anyDuplicated(engines)||!all(engines %in% c("native","cSEM","seminr","plssem","plspm"))) .pls_abort("Specify unique explicit PLS engines.")
  estimator <- match.arg(estimator,c("PLS","PLSc"))
  fits <- list(); status <- list(); orientation <- list(); rows <- list()
  for(e in engines) {
    res <- tryCatch(pls_fit(model,data,engine=e,estimator=estimator),error=function(err) err)
    ok <- !inherits(res,"error")
    if(ok) fits[[e]] <- res
    status[[e]] <- data.frame(engine=e,ok=ok,message=if(ok) "estimated" else conditionMessage(res),stringsAsFactors=FALSE)
  }
  status_table <- do.call(rbind,status)
  status_table$path_extraction <- vapply(engines,function(e) {
    if(is.null(fits[[e]])) return("fit failed")
    tryCatch({pls_backend_table(fits[[e]],"paths"); "schema checked"},error=function(err) conditionMessage(err))
  },character(1))
  status_table$comparison_status <- rep("not compared",length(engines))
  ref_name <- if("native" %in% names(fits)) "native" else if(length(fits)) names(fits)[1] else NA_character_
  if(!is.na(ref_name)) {
    status_table$comparison_status[status_table$engine==ref_name] <- "reference"
    for(e in setdiff(names(fits),ref_name)) {
      z <- tryCatch(.pls_compare_fit_pair(fits[[ref_name]],fits[[e]],min_alignment),error=function(err) err)
      i <- status_table$engine==e
      if(inherits(z,"error")) status_table$comparison_status[i] <- conditionMessage(z) else {
        rows[[e]] <- z$comparison; orientation[[e]] <- z$orientation
        status_table$comparison_status[i] <- if(all(is.finite(z$comparison$abs_diff))) "aligned; descriptive" else "alignment incomplete"
      }
    }
  }
  structure(list(fits=fits,status=status_table,comparison=if(length(rows)) do.call(rbind,rows) else data.frame(),
    reference=ref_name,orientation=orientation,min_alignment=min_alignment,
    caution="Alignment is a loading-vector diagnostic, not measurement equivalence, equal scaling or verified estimation sample."),class="plssem_engine_comparison")
}
