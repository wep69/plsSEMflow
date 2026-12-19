# Complete linear recursive path decomposition -----------------------------
.pls_effect_routes <- function(p, max_paths) {
  nodes <- unique(c(p$from,p$to)); routes <- list(); count <- 0L
  walk <- function(node, edges, visited) {
    for (j in which(p$from==node)) {
      dest <- p$to[j]
      if (dest %in% visited) .pls_abort("Cyclic structural model.")
      e <- c(edges,j); v <- c(visited,dest)
      count <<- count+1L
      if(count>max_paths) .pls_abort("Path enumeration exceeded max_paths; simplify the model or explicitly increase the limit.")
      routes[[count]] <<- list(from=v[1L],to=dest,edges=e,nodes=v)
      walk(dest,e,v)
    }
  }
  for (node in nodes) walk(node,integer(),node)
  routes
}

.pls_boot_reference <- function(fit) list(model=fit$model,data=fit$native$data_used,
  settings=fit$native$settings,theta=.pls_boot_extract(fit$native))

.pls_mediation_class <- function(d,i) {
  if(any(!is.finite(c(d,i)))) return("undetermined")
  direction <- function(x) if(x[1]>0) 1L else if(x[2]<0) -1L else 0L
  a <- direction(d); b <- direction(i)
  if(a!=0L && b!=0L) return(if(a==b) "complementary" else "competitive")
  if(b!=0L) return("indirect_only")
  if(a!=0L) return("direct_only")
  "neither_detected"
}

#' Interpret complete linear structural effects
#'
#' Summarizes direct, specific indirect, total indirect, and total effects with mediation classification, R2, f2, and VIF, with cautions.
#'
#' @param fit Converged native fit of a recursive linear model.
#' @param boot Optional native bootstrap from this exact fit, generated with
#'   version 0.1.0.9008 or later. NULL omits intervals.
#' @param lang English or Brazilian Portuguese.
#' @param level Two-sided percentile confidence level; defaults to bootstrap level
#'   or .95 without bootstrap.
#' @param max_paths Positive integer cap on enumerated directed paths.
#' @return List of effects, mediation, R2, f2, VIF, cautions and settings.
#' @details Products and sums are evaluated within each aligned bootstrap draw.
#'   For each pair, all effects use the same finite draws across its constituent
#'   paths. Percentile intervals are suppressed below 20 valid draws or 90 percent
#'   valid draws. These are computational guards, not coverage guarantees.
#'   Classification follows Zhao, Lynch and Chen (2010), doi:10.1086/651257,
#'   using the aggregate indirect effect and estimated direct effect. An omitted
#'   direct path is a model constraint, not evidence of zero effect. Intervals
#'   are marginal and unadjusted. No causal claim or automatic deletion.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' boot <- pls_bootstrap(fit, R = 49L, seed = 1L)
#' si <- pls_structural_interpret(fit, boot = boot, lang = "pt")
#' si$effects
#' si$cautions
#' @export
pls_structural_interpret <- function(fit, boot=NULL, lang=c("en","pt"),
                                     level=NULL, max_paths=10000L) {
  .pls_check_fit(fit); lang <- match.arg(lang)
  if(!identical(fit$engine,"native") || !isTRUE(fit$native$converged))
    .pls_abort("Structural interpretation requires a converged native fit.")
  if(!is.numeric(max_paths) || length(max_paths)!=1L || !is.finite(max_paths) ||
      max_paths<1 || max_paths!=floor(max_paths) || max_paths>.Machine$integer.max)
    .pls_abort("max_paths must be a positive integer.")
  if(is.null(level)) level <- if(is.null(boot)) .95 else boot$level
  if(!is.numeric(level) || length(level)!=1L || !is.finite(level) || level<=0 || level>=1)
    .pls_abort("level must be between zero and one.")
  tr_structural <- function(en,pt) if(lang=="pt") pt else en
  p <- fit$native$paths
  if(any(!is.finite(p$estimate))) .pls_abort("Nonfinite structural coefficients.")
  keys <- if(nrow(p)) paste0("path::",p$from," -> ",p$to) else character()
  if(anyDuplicated(keys)) .pls_abort("Ambiguous path labels.")
  D <- matrix(numeric(),0L,nrow(p)); R <- 0L
  if(!is.null(boot)) {
    if(!inherits(boot,"plssem_bootstrap") || !identical(boot$engine,"native") ||
       !identical(boot$reference,.pls_boot_reference(fit)))
      .pls_abort("Bootstrap provenance mismatch or missing; regenerate native bootstrap from this fit.")
    if(!is.matrix(boot$draws) || !all(keys %in% colnames(boot$draws)) ||
       nrow(boot$draws)!=boot$R) .pls_abort("Invalid bootstrap path draws.")
    D <- boot$draws[,keys,drop=FALSE]; R <- nrow(D)
  }
  min_effect_draws <- max(20L, if(is.null(boot$min_valid)) 2L else boot$min_valid)
  min_effect_fraction <- max(.90, if(is.null(boot$min_valid_fraction)) 0 else boot$min_valid_fraction)
  routes <- .pls_effect_routes(p,max_paths)
  rows <- list(); med <- list()
  pairs <- unique(data.frame(from=vapply(routes,function(x)x$from,character(1)),
                             to=vapply(routes,function(x)x$to,character(1))))
  for(k in seq_len(nrow(pairs))) {
    from <- pairs$from[k]; to <- pairs$to[k]
    rr <- Filter(function(x) x$from==from && x$to==to,routes)
    edge <- unique(unlist(lapply(rr,function(x)x$edges)))
    valid <- if(R) apply(is.finite(D[,edge,drop=FALSE]),1,all) else logical()
    d <- D[valid,,drop=FALSE]
    est <- vapply(rr,function(x) prod(p$estimate[x$edges]),numeric(1))
    if(any(!is.finite(est)) || !is.finite(sum(est))) .pls_abort("Nonfinite derived point effects.")
    vals <- matrix(0,nrow(d),length(rr))
    if(nrow(d)) for(j in seq_along(rr)) vals[,j] <- apply(d[,rr[[j]]$edges,drop=FALSE],1,prod)
    # All reported quantities for a pair share the same draw support, including
    # protection against nonfinite products or sums.
    direct <- which(lengths(lapply(rr,function(x)x$edges))==1L)
    indirect <- setdiff(seq_along(rr),direct)
    if(nrow(vals)) vals <- vals[apply(is.finite(vals),1,all) & is.finite(rowSums(vals)) &
      is.finite(rowSums(vals[,indirect,drop=FALSE])),,drop=FALSE]
    nv <- nrow(vals); frac <- if(R) nv/R else NA_real_
    add_structural <- function(type,path,estimate,draws) {
      if(!is.finite(estimate)) .pls_abort("Nonfinite derived point effect.")
      ci <- c(NA_real_,NA_real_)
      if(R && nv>=min_effect_draws && frac>=min_effect_fraction && all(is.finite(draws)))
        ci <- .pls_quantile(draws,c((1-level)/2,(1+level)/2))
      signtext <- if(estimate>0) tr_structural("Positive estimate.","Estimativa positiva.") else if(estimate<0) tr_structural("Negative estimate.","Estimativa negativa.") else tr_structural("Zero estimate.","Estimativa nula.")
      evidence <- if(!all(is.finite(ci))) tr_structural("Interval unavailable.","Intervalo indispon\u00edvel.") else if(ci[1]>0 || ci[2]<0) tr_structural("Interval excludes zero.","Intervalo exclui zero.") else tr_structural("Interval includes zero; not proof of no effect.","Intervalo inclui zero; n\u00e3o comprova aus\u00eancia de efeito.")
      rows[[length(rows)+1L]] <<- data.frame(from=from,to=to,effect=type,path=path,estimate=estimate,
        boot_se=if(nv>=2L) stats::sd(draws) else NA_real_,conf_low=ci[1],conf_high=ci[2],
        n_valid=nv,valid_fraction=frac,R=R,CI_method=if(R) "percentile" else NA_character_,
        interpretation=paste(signtext,evidence),stringsAsFactors=FALSE)
      ci
    }
    dc <- ic <- c(NA_real_,NA_real_)
    if(length(direct)) dc <- add_structural("direct",paste(from,to,sep=" -> "),est[direct],vals[,direct])
    for(j in indirect) add_structural("specific_indirect",paste(rr[[j]]$nodes,collapse=" -> "),est[j],vals[,j])
    if(length(indirect)) {
      ic <- add_structural("total_indirect","",sum(est[indirect]),rowSums(vals[,indirect,drop=FALSE]))
      category <- if(!length(direct)) "direct_constrained" else .pls_mediation_class(dc,ic)
      message <- switch(category,complementary=tr_structural("Complementary mediation pattern.","Padr\u00e3o de media\u00e7\u00e3o complementar."),
        competitive=tr_structural("Competitive mediation pattern.","Padr\u00e3o de media\u00e7\u00e3o competitiva."),
        indirect_only=tr_structural("Only indirect effect detected.","Apenas efeito indireto detectado."),
        direct_only=tr_structural("Only direct effect detected.","Apenas efeito direto detectado."),
        neither_detected=tr_structural("Neither effect detected; not evidence of absence.","Nenhum efeito detectado; n\u00e3o comprova aus\u00eancia."),
        direct_constrained=tr_structural("Direct path omitted by model; classification not applicable.","Caminho direto omitido pelo modelo; classifica\u00e7\u00e3o n\u00e3o aplic\u00e1vel."),
        undetermined=tr_structural("Intervals unavailable; classification undetermined.","Intervalos indispon\u00edveis; classifica\u00e7\u00e3o indeterminada."))
      med[[length(med)+1L]] <- data.frame(from=from,to=to,classification=category,interpretation=message,stringsAsFactors=FALSE)
    }
    add_structural("total","",sum(est),rowSums(vals))
  }
  effects <- if(length(rows)) do.call(rbind,rows) else data.frame(from=character(),to=character(),effect=character(),path=character(),estimate=numeric(),boot_se=numeric(),conf_low=numeric(),conf_high=numeric(),n_valid=integer(),valid_fraction=numeric(),R=integer(),CI_method=character(),interpretation=character())
  mediation <- if(length(med)) do.call(rbind,med) else data.frame(from=character(),to=character(),classification=character(),interpretation=character())
  a <- pls_structural_assess(fit)
  a$r2$interpretation <- vapply(a$r2$R2,function(x) if(!is.finite(x)) tr_structural("Undefined or exogenous.","Indefinido ou ex\u00f3geno.") else tr_structural("In-sample explained score variance; not predictive performance.","Vari\u00e2ncia do escore explicada na amostra; n\u00e3o \u00e9 desempenho preditivo."),character(1))
  a$f2$interpretation <- rep(tr_structural("Fixed-score incremental explained variance; not a re-estimated reduced PLS model.","Vari\u00e2ncia explicada incremental com escores fixos; sem reestimar o PLS reduzido."),nrow(a$f2))
  a$vif$interpretation <- rep(tr_structural("Structural collinearity; assess instability and theory.","Colinearidade estrutural; avalie instabilidade e teoria."),nrow(a$vif))
  n <- nrow(fit$native$data_used); units <- if(!is.null(boot) && identical(boot$unit,"cluster")) boot$n_clusters else n
  cautions <- c(tr_structural("Associations under assumed recursive ordering; no causal identification from this analysis alone.","Associa\u00e7\u00f5es sob ordena\u00e7\u00e3o recursiva assumida; a an\u00e1lise isolada n\u00e3o identifica causalidade."),
    tr_structural("Assess measurement quality before structural interpretation.","Avalie a qualidade da medi\u00e7\u00e3o antes da interpreta\u00e7\u00e3o estrutural."),
    tr_structural("Marginal intervals are not simultaneous; exploratory mediation classification does not prove absence of effects.","Intervalos marginais n\u00e3o s\u00e3o simult\u00e2neos; classifica\u00e7\u00e3o explorat\u00f3ria n\u00e3o comprova aus\u00eancia de efeitos."),
    tr_structural("R2 and f2 are in-sample score diagnostics; evaluate prediction separately.","R\u00b2 e f\u00b2 s\u00e3o diagn\u00f3sticos de escores na amostra; avalie a predi\u00e7\u00e3o separadamente."),
    tr_structural("Opposing specific indirect effects may cancel in the aggregate; inspect each route.","Efeitos indiretos espec\u00edficos opostos podem se cancelar no agregado; examine cada caminho."))
  if(units<100L) cautions <- c(cautions,tr_structural("Fewer than 100 units: descriptive flag, not a minimum; evaluate prospective power and sensitivity.","Menos de 100 unidades: alerta descritivo, n\u00e3o m\u00ednimo; avalie pot\u00eancia prospectiva e sensibilidade."))
  if(is.null(boot) || identical(boot$unit,"case")) cautions <- c(cautions,tr_structural("Row independence is not verified; use the correct experimental resampling unit.","Independ\u00eancia das linhas n\u00e3o verificada; use a unidade experimental de reamostragem apropriada."))
  if(R) cautions <- c(cautions,tr_structural("All effect intervals are percentile intervals conditional on finite draws; the guard is not a coverage guarantee.","Todos os intervalos de efeitos s\u00e3o percentis condicionados a r\u00e9plicas finitas; a guarda n\u00e3o garante cobertura."))
  if(R && R<999L) cautions <- c(cautions,tr_structural("Few bootstrap replicates; assess interval stability.","Poucas r\u00e9plicas bootstrap; avalie a estabilidade dos intervalos."))
  list(effects=effects,mediation=mediation,r2=a$r2,f2=a$f2,vif=a$vif,cautions=cautions,
       settings=list(lang=lang,engine=fit$engine,level=level,R=R,interval=if(R) "percentile" else NULL,
                     seed=boot$seed,unit=boot$unit,cluster=boot$cluster_name,n_rows=n,n_units=units,max_paths=max_paths))
}
