# Strict, model-keyed backend extraction. Never infer direction from nonzero cells.
.pls_backend_matrix_cells <- function(x, rows, cols) {
  if (!is.matrix(x) || !is.numeric(x) || is.null(rownames(x)) ||
      is.null(colnames(x)) || anyNA(rownames(x)) || anyNA(colnames(x)) ||
      anyDuplicated(rownames(x)) || anyDuplicated(colnames(x)) ||
      !all(rows %in% rownames(x)) || !all(cols %in% colnames(x)))
    .pls_abort("Unsupported backend matrix schema or missing parameter names.")
  as.numeric(x[cbind(match(rows, rownames(x)), match(cols, colnames(x)))])
}

.pls_backend_key_values <- function(keys, values, wanted) {
  if (!is.numeric(values) || length(keys)!=length(values) || anyNA(keys) ||
      anyDuplicated(keys) || !all(wanted %in% keys))
    .pls_abort("Unsupported backend parameter table or missing/duplicate keys.")
  as.numeric(values[match(wanted, keys)])
}

.pls_backend_guard <- function(fit) {
  .pls_check_fit(fit)
  if (.pls_is_advanced(fit$model) || length(fit$audit$ordered) ||
      isTRUE(fit$audit$multilevel))
    .pls_abort("Unified extraction currently supports continuous first-order recursive models only.")
  if (fit$engine=="native" && !isTRUE(fit$native$converged))
    .pls_abort("Native fit did not converge.")
  invisible(TRUE)
}

.pls_backend_point <- function(fit, component) {
  .pls_backend_guard(fit)
  if(component %in% c("alpha","htmt","htmt2","formative_vif")) return(.pls_backend_input_diagnostics(fit,component))
  if(component=="effects") return(.pls_backend_effect_points(fit))
  e <- fit$engine; b <- fit$backend
  p <- .pls_paths_df(fit$model)
  cn <- .pls_construct_names(fit$model)
  end <- unique(p$to)
  m <- do.call(rbind,lapply(fit$model$measurement$constructs,function(cst)
    data.frame(construct=cst$name,indicator=cst$indicators,stringsAsFactors=FALSE)))
  if(e=="native") return(switch(component,paths=fit$native$paths,
    loadings=fit$native$loadings,weights=fit$native$weights,
    r2=pls_structural_assess(fit)$r2,scores=fit$native$scores))
  if(e=="cSEM" && (is.null(b$Estimates) || !is.list(b$Estimates)))
    .pls_abort("Expected a single cSEM result with Estimates; multigroup/higher-order extraction unavailable.")
  if(!e %in% c("cSEM","seminr","plspm","plssem")) .pls_abort("Unsupported backend.")
  if(e=="plssem") {
    .pls_require("plssem")
    if(!inherits(b,"PlsModel")) .pls_abort("Expected a single plssem PlsModel.")
  }
  if(component=="paths") {
    v <- switch(e,
      cSEM={a<-b$Estimates$Path_estimates
        if(is.data.frame(a)) {
          if(!all(c("Name","Estimate") %in% names(a))) .pls_abort("Unsupported cSEM path table schema.")
          .pls_backend_key_values(gsub("[[:space:]]+","",as.character(a$Name)),a$Estimate,paste0(p$to,"~",p$from))
        } else .pls_backend_matrix_cells(a,p$to,p$from)},
      seminr=.pls_backend_matrix_cells(b$path_coef,p$from,p$to),
      plspm=.pls_backend_matrix_cells(b$path_coefs,p$to,p$from),
      plssem={a<-plssem::parameter_estimates(b)
        if(!is.data.frame(a)||!all(c("lhs","op","rhs","est") %in% names(a))) .pls_abort("Unsupported plssem parameter table schema.")
        .pls_backend_key_values(paste(a$lhs,a$op,a$rhs,sep="\r"),a$est,paste(p$to,"~",p$from,sep="\r"))})
    return(data.frame(from=p$from,to=p$to,estimate=v,stringsAsFactors=FALSE))
  }
  if(component %in% c("loadings","weights")) {
    field <- if(component=="loadings") "loading" else "weight"
    v <- switch(e,
      cSEM={a<-b$Estimates[[if(field=="loading") "Loading_estimates" else "Weight_estimates"]]
        if(is.data.frame(a)) {
          if(!all(c("Name","Estimate") %in% names(a))) .pls_abort("Unsupported cSEM measurement table schema.")
          .pls_backend_key_values(gsub("[[:space:]]+","",as.character(a$Name)),a$Estimate,paste0(m$construct,if(field=="loading") "=~" else "<~",m$indicator))
        } else .pls_backend_matrix_cells(a,m$construct,m$indicator)},
      seminr=.pls_backend_matrix_cells(b[[paste0("outer_",component)]],m$indicator,m$construct),
      plspm={a<-b$outer_model
        if(!is.data.frame(a)||!all(c("name","block",field) %in% names(a))) .pls_abort("Unsupported plspm outer model schema.")
        .pls_backend_key_values(paste(a$block,a$name,sep="\r"),a[[field]],paste(m$construct,m$indicator,sep="\r"))},
      plssem={if(field=="weight") .pls_abort("Unified plssem weights are not verified; use backend-specific extraction.")
        a<-plssem::parameter_estimates(b)
        if(!is.data.frame(a)||!all(c("lhs","op","rhs","est") %in% names(a))) .pls_abort("Unsupported plssem parameter table schema.")
        .pls_backend_key_values(paste(a$lhs,a$op,a$rhs,sep="\r"),a$est,paste(m$construct,"=~",m$indicator,sep="\r"))})
    m[[field]] <- v; return(m)
  }
  if(component=="r2") {
    adj <- rep(NA_real_,length(end))
    val <- switch(e,
      cSEM=.pls_backend_key_values(names(b$Estimates$R2),b$Estimates$R2,end),
      seminr={adj <- .pls_backend_matrix_cells(b$rSquared,rep("AdjR^2",length(end)),end)
        .pls_backend_matrix_cells(b$rSquared,rep("R^2",length(end)),end)},
      plspm={a<-b$inner_summary
        if(!is.data.frame(a)||!"R2" %in% names(a)) .pls_abort("Unsupported plspm R2 schema.")
        .pls_backend_key_values(rownames(a),a$R2,end)},
      plssem={a<-plssem::pls_inspect(b,"r2.lv"); .pls_backend_key_values(names(a),a,end)})
    return(data.frame(construct=cn,R2=val[match(cn,end)],R2_adjusted=adj[match(cn,end)],stringsAsFactors=FALSE))
  }
  if(component=="scores") {
    a <- switch(e,cSEM=b$Estimates$Construct_scores,seminr=b$construct_scores,
      plspm=b$scores,plssem=.pls_abort("Unified plssem score extraction is not verified; use backend-specific extraction."))
    if(!(is.data.frame(a)||is.matrix(a)) || is.null(colnames(a)) || anyDuplicated(colnames(a)) || !all(cn %in% colnames(a)))
      .pls_abort("Unsupported backend score schema.")
    a <- as.data.frame(a[,cn,drop=FALSE]); if(!all(vapply(a,is.numeric,logical(1)))) .pls_abort("Backend scores are not numeric.")
    return(a)
  }
  .pls_abort("Unsupported component.")
}

#' Extract named point estimates across engines
#'
#' Continuous first-order recursive models only. Estimates retain backend
#' orientation, scale and meaning; equal column names do not imply equivalent
#' estimands. External score rows are in backend order, not matched to input.
#' Input diagnostics are explicitly labelled; no measurement invariance is inferred.
#' @param fit A fitted plssem_fit.
#' @param component paths, loadings, weights, r2, scores, alpha, htmt, htmt2, formative_vif or effects.
#' @return A data frame with source, estimator and backend version attributes.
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
#' pls_backend_table(fit, "paths")
#' pls_backend_table(fit, "loadings")
#' pls_backend_table(fit, "r2")
#' pls_backend_table(fit, "effects")
#' @export
pls_backend_table <- function(fit,component=c("paths","loadings","weights","r2","scores","alpha","htmt","htmt2","formative_vif","effects")) {
  component <- match.arg(component)
  dat <- .pls_backend_point(fit,component)
  attr(dat,"backend_source") <- list(engine=fit$engine,estimator=fit$estimator,
    version=fit$audit$backend_version,component=component,
    validation=if(fit$engine=="native") "native" else "schema checked; runtime validation pending",
    row_order=if(component=="scores") "backend order; no input-row mapping" else "model keys")
  if(any(vapply(dat,function(z) is.numeric(z)&&any(!is.finite(z)),logical(1))) && component!="r2")
    .pls_warn("Non-finite backend results retained; inspect admissibility and convergence.")
  dat
}
