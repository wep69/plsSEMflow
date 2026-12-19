# Orientation only: cosine of matched loading vectors, no row matching assumed.
.pls_loading_orientation <- function(ref, other, constructs, min_alignment=.8) {
  req <- c("construct","indicator","loading")
  if(!all(req %in% names(ref)) || !all(req %in% names(other))) .pls_abort("Invalid loading schema.")
  loading_keys <- function(z) paste(z$construct,z$indicator,sep="\r")
  a <- loading_keys(ref); b <- loading_keys(other)
  if(anyNA(ref$construct) || anyNA(ref$indicator) || anyNA(other$construct) || anyNA(other$indicator) || anyDuplicated(a) || anyDuplicated(b) || !setequal(a,b)) .pls_abort("Loading keys differ or are duplicated.")
  other <- other[match(a,b),,drop=FALSE]
  out <- data.frame(construct=constructs,cosine=NA_real_,orientation=NA_real_)
  for(i in seq_along(constructs)) {
    j <- ref$construct==constructs[i]; x <- ref$loading[j]; y <- other$loading[j]
    if(!length(x) || any(!is.finite(c(x,y))) || max(abs(x))<1e-8 || max(abs(y))<1e-8) next
    x <- x/max(abs(x)); y <- y/max(abs(y))
    cs <- sum(x*y)/sqrt(sum(x*x)*sum(y*y))
    out$cosine[i] <- cs
    if(is.finite(cs) && abs(cs)>=min_alignment) out$orientation[i] <- sign(cs)
  }
  out
}

.pls_compare_fit_pair <- function(ref, other, min_alignment=.8) {
  if(!identical(ref$model,other$model) || !identical(ref$data,other$data) || !identical(ref$estimator,other$estimator)) .pls_abort("Model, data or requested estimator differ.")
  vars <- .pls_manifest_names(ref$model); d <- ref$data[vars]
  if(!all(vapply(d,is.numeric,logical(1))) || any(!is.finite(as.matrix(d)))) .pls_abort("Comparison requires identical complete finite numeric input data.")
  p <- pls_backend_table(ref,"paths"); q <- pls_backend_table(other,"paths")
  path_keys <- function(z) paste(z$from,z$to,sep="\r")
  if(anyDuplicated(path_keys(p)) || anyDuplicated(path_keys(q)) || !setequal(path_keys(p),path_keys(q))) .pls_abort("Path keys differ or are duplicated.")
  q <- q[match(path_keys(p),path_keys(q)),,drop=FALSE]
  ori <- .pls_loading_orientation(pls_backend_table(ref,"loadings"),pls_backend_table(other,"loadings"),.pls_construct_names(ref$model),min_alignment)
  s <- stats::setNames(ori$orientation,ori$construct)
  aligned <- q$estimate*unname(s[p$from]*s[p$to])
  aligned[!is.finite(aligned)] <- NA_real_
  delta <- abs(p$estimate-aligned); delta[!is.finite(delta)] <- NA_real_
  list(comparison=data.frame(reference=ref$engine,engine=other$engine,path=paste(p$from,"->",p$to),
    reference_estimate=p$estimate,engine_estimate=q$estimate,abs_diff=delta,
    aligned_estimate=aligned,raw_abs_diff=abs(p$estimate-q$estimate),
    alignment_status=ifelse(is.na(delta),"inconclusive","aligned"),stringsAsFactors=FALSE),orientation=ori)
}

.pls_check_comparison_controls <- function(min_alignment, tolerance=NULL) {
  if(!is.numeric(min_alignment)||length(min_alignment)!=1L||!is.finite(min_alignment)||min_alignment<=0||min_alignment>1) .pls_abort("min_alignment must be in (0,1].")
  if(!is.null(tolerance) && (!is.numeric(tolerance)||length(tolerance)!=1L||!is.finite(tolerance)||tolerance<0)) .pls_abort("tolerance must be a finite nonnegative number.")
}

#' Extract cSEM importance and performance for publication
#'
#' Extracts importance and performance point estimates for selected
#' attributes of one target construct from a single-group [pls_ipma()]
#' result, using the backend's named fields.
#' @param ipma A single-group result from pls_ipma().
#' @param target Name of the target construct.
#' @param attributes Names of selected constructs or indicators.
#' @param level Construct or indicator level.
#' @return Data frame of point estimates on backend scales; no uncertainty.
#' @details Uses named backend fields, not empirical range normalization. User
#'   must establish theoretically comparable scales, orientation and model suitability.
#'   Zero importance is retained; selection of relevant ancestors is user's responsibility.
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
#'   ipma <- pls_ipma(fit_csem)
#'   pls_ipma_table(ipma, target = "YIELD",
#'                  attributes = c("SOIL", "NUTR"))
#' }
#' @export
pls_ipma_table <- function(ipma,target,attributes,level=c("construct","indicator")) {
  level <- match.arg(level)
  if(!inherits(ipma,"cSEMIPMA") || inherits(ipma,"cSEMIPMA_multi")) .pls_abort("Expected a single-group cSEMIPMA result.")
  if(!is.character(target)||length(target)!=1L||is.na(target)||!nzchar(target)||!is.character(attributes)||!length(attributes)||anyNA(attributes)||anyDuplicated(attributes)) .pls_abort("Specify one target and unique attributes.")
  a <- ipma[[if(level=="construct") "Construct" else "Indicator"]]
  if(!is.list(a) || is.null(a$Importance) || is.null(a$Performance)) .pls_abort("Unsupported IPMA schema.")
  imp <- .pls_backend_matrix_cells(a$Importance,rep(target,length(attributes)),attributes)
  perf <- .pls_backend_key_values(names(a$Performance),a$Performance,attributes)
  out <- data.frame(target=target,attribute=attributes,level=level,importance=imp,performance=perf,stringsAsFactors=FALSE)
  attr(out,"caution") <- "Backend point estimates; verify theoretical scales, positive orientation and model suitability. No confidence intervals."
  attr(out,"publication_notes") <- attr(out,"caution")
  attr(out,"publication_settings") <- list(engine="cSEM",component="ipma",level=level,target=target,uncertainty="none")
  out
}
