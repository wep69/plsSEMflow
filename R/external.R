# External interoperability ------------------------------------------------

#' Export a model/data bundle for external comparison
#'
#' Writes the data, the cSEM-dialect model syntax and, when `jsonlite` is
#' available, a JSON specification into a directory that can be taken to an
#' external PLS-SEM program for independent estimation.
#' @param model Model specification.
#' @param data Data frame.
#' @param dir Destination directory.
#' @return The output directory, invisibly.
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
#' dir <- file.path(tempdir(), "plssem_external_bundle")
#' pls_export_external(m, d, dir = dir)
#' list.files(dir)
#' @export
pls_export_external <- function(model,data,dir="plssem_external_bundle"){
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  utils::write.csv(data,file.path(dir,"data.csv"),row.names=FALSE)
  writeLines(pls_syntax(model),file.path(dir,"model_csem_syntax.txt"))
  spec<-list(name=model$name,constructs=lapply(model$measurement$constructs,unclass),relations=lapply(model$structural$relations,unclass))
  if(requireNamespace("jsonlite",quietly=TRUE)) jsonlite::write_json(spec,file.path(dir,"model.json"),pretty=TRUE,auto_unbox=TRUE)
  invisible(normalizePath(dir,mustWork=FALSE))
}

#' Import a standardized external-results CSV
#'
#' Reads a CSV of parameter estimates produced by an external program. The
#' file must contain at least the columns `parameter` and `estimate`, using
#' parameter labels such as `"SOIL -> NUTR"` for structural paths.
#' @param file CSV containing at least parameter, estimate, and optionally conf_low/conf_high.
#' @return Data frame.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' write.csv(data.frame(parameter = c("SOIL -> NUTR", "NUTR -> YIELD"),
#'                      estimate = c(0.53, 0.55)),
#'           f, row.names = FALSE)
#' pls_import_external(f)
#' @export
pls_import_external <- function(file){x<-utils::read.csv(file,check.names=FALSE);if(!all(c("parameter","estimate")%in%names(x))) .pls_abort("External result CSV must contain 'parameter' and 'estimate'.");x}

#' Compare native parameters with external results
#'
#' Merges the native structural path estimates with an external results
#' table (see [pls_import_external()]) by parameter label and reports the
#' signed and absolute differences.
#' @param fit Native fitted model.
#' @param external Data frame from `pls_import_external()`.
#' @return Parameter comparison table.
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
#' external <- data.frame(
#'   parameter = c("SOIL -> NUTR", "NUTR -> YIELD"),
#'   estimate = c(0.53, 0.55)
#' )
#' pls_compare_external(fit, external)
#' @export
pls_compare_external <- function(fit,external){.pls_check_fit(fit);if(fit$engine!="native") .pls_abort("Comparison currently uses native paths as the internal reference.");p<-fit$native$paths;p$parameter<-paste(p$from,p$to,sep=" -> ");m<-merge(p[,c("parameter","estimate")],external[,c("parameter","estimate")],by="parameter",suffixes=c("_internal","_external"));m$difference<-m$estimate_internal-m$estimate_external;m$abs_difference<-abs(m$difference);m}
