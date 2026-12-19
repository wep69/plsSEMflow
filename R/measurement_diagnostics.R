# Strict-positive HTMT2: no silent absolute transformation or recoding.
.pls_htmt2 <- function(data, blocks) {
  cn <- names(blocks)
  H <- matrix(1, length(cn), length(cn), dimnames = list(cn, cn))
  C <- suppressWarnings(stats::cor(data[, unique(unlist(blocks)), drop = FALSE]))
  for (i in seq_along(cn)) for (j in seq_along(cn)) if (i < j) {
    a <- C[blocks[[i]], blocks[[i]], drop = FALSE]
    b <- C[blocks[[j]], blocks[[j]], drop = FALSE]
    x <- a[upper.tri(a)]; y <- b[upper.tri(b)]
    z <- as.vector(C[blocks[[i]], blocks[[j]], drop = FALSE])
    v <- c(x, y, z)
    H[i,j] <- H[j,i] <- if (!length(x) || !length(y) ||
      any(!is.finite(v) | v <= 0)) NA_real_ else
      exp(mean(log(z)) - (mean(log(x)) + mean(log(y)))/2)
  }
  H
}

.pls_fornell_score <- function(scores, reliability) {
  cn <- as.character(reliability$construct)
  if (!length(cn)) return(NULL)
  H <- abs(stats::cor(scores[, cn, drop = FALSE]))
  diag(H) <- sqrt(reliability$AVE)
  H
}

.pls_cross_loadings <- function(data, scores, constructs) {
  C <- stats::cor(data[, unique(unlist(lapply(constructs, function(x) x$indicators))), drop = FALSE], scores)
  do.call(rbind, lapply(constructs, function(x) {
    inds <- x$indicators
    do.call(rbind, lapply(colnames(C), function(target) {
      data.frame(construct=x$name, indicator=inds, target=target,
        own=target == x$name, correlation=as.numeric(C[inds,target]), stringsAsFactors=FALSE)
    }))
  }))
}

.pls_measure_pairs <- function(H, metric) {
  if (is.null(H) || nrow(H) < 2L) return(data.frame(metric=character(), construct=character(), target=character(), estimate=numeric()))
  ij <- which(upper.tri(H), arr.ind=TRUE)
  data.frame(metric=metric, construct=rownames(H)[ij[,1]], target=colnames(H)[ij[,2]],
             estimate=unname(H[ij]), stringsAsFactors=FALSE)
}

#' Interpret native measurement diagnostics
#'
#' Interprets loadings, reliability, HTMT, cross-loadings, and formative collinearity of a native fit against descriptive reference values, with cautions.
#' @param fit Converged native fit.
#' @param lang Language of interpretations, English or Brazilian Portuguese.
#' @param R Number of indicator-correlation bootstrap replicates. Zero skips resampling.
#' @param seed Optional random seed.
#' @param level Two-sided percentile interval confidence level.
#' @param unit Resample cases or whole clusters for HTMT and HTMT2 only.
#' @param cluster Name of cluster column in the complete-case analysis sample.
#' @param htmt_ref Reference value for both HTMT variants, strictly positive.
#' @param vif_ref Positive reference value for formative/composite VIF.
#' @return List of diagnostic rows with interpretation, cautions, HTMT interval table and metadata.
#' @details Reference thresholds are not automatic decisions. The native
#'   score-based reliability and Fornell-Larcker are descriptive, not PLSc.
#'   Strict-positive HTMT2 is undefined if a required correlation is nonpositive;
#'   no indicators are recoded. Percentile intervals resample indicator rows or
#'   whole clusters without model refits because HTMT depends only on indicator
#'   correlations. Undefined replicates are counted, not replaced. Intervals are
#'   conditional on defined draws and are suppressed below 90 percent valid
#'   draws or fewer than 20 valid draws. These are computational guards, not
#'   coverage guarantees. No formal validity test or automatic deletion.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' mi <- pls_measurement_interpret(fit)
#' head(mi$table)
#' mi_pt <- pls_measurement_interpret(fit, lang = "pt")
#' mi_pt$cautions
#' @export
pls_measurement_interpret <- function(fit, lang=c("en","pt"), R=0L, seed=NULL,
                                      level=.95, unit=c("case","cluster"), cluster=NULL,
                                      htmt_ref=.90, vif_ref=5) {
  .pls_check_fit(fit); lang <- match.arg(lang); unit <- match.arg(unit)
  if (!identical(fit$engine,"native") || !isTRUE(fit$native$converged))
    .pls_abort("Measurement interpretation requires a converged native fit.")
  if (!is.numeric(R) || length(R)!=1L || !is.finite(R) || R<0 || R!=floor(R) || R>.Machine$integer.max)
    .pls_abort("R must be a nonnegative integer.")
  if (!is.numeric(level) || length(level)!=1L || !is.finite(level) || level<=0 || level>=1)
    .pls_abort("level must be between zero and one.")
  for (v in list(htmt_ref,vif_ref)) if (!is.numeric(v) || length(v)!=1L || !is.finite(v) || v<=0)
    .pls_abort("References must be positive finite scalars.")
  tr <- function(en,pt) if (lang=="pt") pt else en
  ma <- pls_measurement_assess(fit); d <- fit$native$data_used
  cs <- fit$model$measurement$constructs
  refl <- Filter(function(x) x$type=="reflective",cs)
  blocks <- stats::setNames(lapply(refl,function(x) x$indicators),vapply(refl,function(x) x$name,character(1)))
  groups <- as.list(seq_len(nrow(d)))
  if (unit=="cluster") {
    if (!is.character(cluster) || length(cluster)!=1L || is.na(cluster) || !cluster %in% names(d))
      .pls_abort("cluster must name a column in the analysis data.")
    g <- d[[cluster]]
    if (!is.atomic(g) || !is.null(dim(g)) || anyNA(g) || any(!nzchar(as.character(g))))
      .pls_abort("Cluster identifiers must be nonmissing scalar labels.")
    groups <- split(seq_len(nrow(d)),as.character(g))
    if (length(groups)<2L) .pls_abort("At least two clusters are required.")
  } else if (!is.null(cluster)) .pls_abort("cluster requires unit = 'cluster'.")
  pairs <- rbind(.pls_measure_pairs(ma$htmt,"HTMT"),.pls_measure_pairs(ma$htmt2,"HTMT2"))
  pairs$boot_se <- pairs$conf_low <- pairs$conf_high <- rep(NA_real_,nrow(pairs))
  pairs$n_valid <- rep(0L,nrow(pairs)); pairs$valid_fraction <- rep(NA_real_,nrow(pairs))
  pairs$R <- rep(as.integer(R),nrow(pairs))
  if (R>0L && nrow(pairs)) {
    old <- .pls_rng_save(); on.exit(.pls_rng_restore(old),add=TRUE)
    if (!is.null(seed)) set.seed(seed)
    draws <- matrix(NA_real_,R,nrow(pairs))
    for (b in seq_len(R)) {
      idx <- unlist(groups[sample.int(length(groups),length(groups),replace=TRUE)],use.names=FALSE)
      z <- d[idx,,drop=FALSE]
      H <- suppressWarnings(.pls_htmt(z,blocks)); H2 <- .pls_htmt2(z,blocks)
      draws[b,] <- c(.pls_measure_pairs(H,"HTMT")$estimate,.pls_measure_pairs(H2,"HTMT2")$estimate)
    }
    pairs$n_valid <- colSums(is.finite(draws)); pairs$valid_fraction <- pairs$n_valid/R
    pairs$boot_se <- vapply(seq_len(ncol(draws)),function(j) { z <- draws[is.finite(draws[,j]),j]; if(length(z)>=2L) stats::sd(z) else NA_real_ },numeric(1))
    for (j in seq_len(nrow(pairs))) if (is.finite(pairs$estimate[j]) && pairs$n_valid[j]>=20L && pairs$valid_fraction[j]>=.90) {
      q <- .pls_quantile(draws[,j],c((1-level)/2,(1+level)/2))
      pairs$conf_low[j] <- q[1]; pairs$conf_high[j] <- q[2]
    }
  }
  rows <- list()
  add <- function(metric,construct,target,value,reference=NA_real_,direction="none",note="",comparison=value) {
    status <- if (is.na(value) || (direction!="none" && is.na(reference))) "undefined" else if (direction=="min") {
      if (comparison>=reference) "within_reference" else "review"
    } else if (direction=="max") {
      if (comparison<reference) "within_reference" else "review"
    } else "descriptive"
    message <- switch(status,undefined=tr("Undefined; inspect data and model.","Indefinido; examine os dados e o modelo."),
      within_reference=tr("Within reference; not proof of validity.","Dentro da refer\u00eancia; n\u00e3o comprova validade."),
      review=tr("Review against theory, design and uncertainty.","Reavaliar considerando teoria, delineamento e incerteza."),
      descriptive=tr("Descriptive; no universal threshold.","Descritivo; sem limiar universal."))
    rows[[length(rows)+1L]] <<- data.frame(metric=metric,construct=construct,target=target,
      estimate=value,reference=reference,status=status,interpretation=trimws(paste(message,note)),stringsAsFactors=FALSE)
  }
  for (i in seq_len(nrow(ma$reliability))) for (metric in c("alpha","rhoC","AVE")) {
    z <- ma$reliability[i,]
    add(metric,z$construct,"",z[[metric]],if(metric=="AVE") .50 else .70,"min",
        switch(metric, alpha=tr("Internal consistency of raw indicators; sensitive to scale and coding.","Consist\u00eancia interna dos indicadores brutos; sens\u00edvel \u00e0 escala e codifica\u00e7\u00e3o."),
          rhoC=tr("Score-based composite reliability; very high values may indicate redundancy.","Confiabilidade composta baseada em escores; valores muito altos podem indicar redund\u00e2ncia."),
          AVE=tr("Mean squared score loading; descriptive convergent evidence.","M\u00e9dia das cargas ao quadrado; evid\u00eancia convergente descritiva.")))
  }
  for (i in seq_len(nrow(ma$loadings))) {
    z <- ma$loadings[i,]; reflective <- z$construct %in% names(blocks)
    add("loading",z$construct,z$indicator,z$loading,if(reflective) .708 else NA_real_,if(reflective) "min" else "none",
        if(reflective) tr("Compare absolute magnitude with the reference; check indicator direction.","Compare a magnitude absoluta com a refer\u00eancia; examine a orienta\u00e7\u00e3o do indicador.") else "", comparison=abs(z$loading))
  }
  for (i in seq_len(nrow(ma$weights))) { z <- ma$weights[i,]; add("weight",z$construct,z$indicator,z$weight,note=tr("Relative contribution to score construction; sign and size depend on orientation and collinearity.","Contribui\u00e7\u00e3o relativa \u00e0 constru\u00e7\u00e3o do escore; sinal e magnitude dependem da orienta\u00e7\u00e3o e colinearidade.")) }
  for (i in seq_len(nrow(ma$formative_vif))) { z <- ma$formative_vif[i,]; add("VIF",z$construct,z$indicator,z$VIF,vif_ref,"max",tr("Indicator collinearity; high values can destabilize weights.","Colinearidade entre indicadores; valores altos podem desestabilizar os pesos.")) }
  for (i in seq_len(nrow(pairs))) { z <- pairs[i,]; add(z$metric,z$construct,z$target,z$estimate,htmt_ref,"max",
    if(z$metric=="HTMT2") tr("Requires positive correlations; no automatic recoding.","Exige correla\u00e7\u00f5es positivas; sem recodifica\u00e7\u00e3o autom\u00e1tica.") else tr("Ratio of between-block to within-block absolute correlations.","Raz\u00e3o entre correla\u00e7\u00f5es absolutas entre blocos e dentro dos blocos.")) }
  FL <- ma$fornell_larcker
  if (!is.null(FL)) for (i in seq_len(nrow(FL))) for (j in seq_len(ncol(FL))) if (i!=j) {
    add("Fornell-Larcker",rownames(FL)[i],colnames(FL)[j],FL[i,j],FL[i,i],
        "max",tr("Score correlation, not latent factor correlation.","Correla\u00e7\u00e3o de escores, n\u00e3o de fatores latentes."))
  }
  cross <- ma$cross_loadings
  for (i in which(!cross$own & cross$construct %in% names(blocks))) {
    z <- cross[i,]; own <- cross$correlation[cross$own & cross$construct==z$construct & cross$indicator==z$indicator]
    add("cross_loading",z$construct,paste(z$indicator,z$target,sep=" / "),z$correlation,abs(own),"max",
      tr("Compare absolute correlations with the assigned score; not a formal validity test.","Compare correla\u00e7\u00f5es absolutas com o escore atribu\u00eddo; n\u00e3o \u00e9 teste formal de validade."),comparison=abs(z$correlation))
  }
  pairs$interpretation <- vapply(seq_len(nrow(pairs)),function(i) {
    if (R==0L) return(tr("Interval not requested.","Intervalo n\u00e3o solicitado."))
    if (!is.finite(pairs$conf_high[i])) return(tr("Interval unavailable; review defined draws.","Intervalo indispon\u00edvel; examine as r\u00e9plicas definidas."))
    if (pairs$conf_high[i]<htmt_ref) tr("Upper limit below reference; conditional evidence only.","Limite superior abaixo da refer\u00eancia; evid\u00eancia condicional.") else tr("Upper limit reaches or exceeds reference; review discrimination.","Limite superior alcan\u00e7a ou supera a refer\u00eancia; examine a discrimina\u00e7\u00e3o.")
  },character(1))
  caution <- c(tr("Thresholds are descriptive references; no automatic indicator deletion.","Limiares s\u00e3o refer\u00eancias descritivas; sem exclus\u00e3o autom\u00e1tica de indicadores."),
    tr("Native score-based diagnostics do not establish common-factor validity.","Diagn\u00f3sticos de escores nativos n\u00e3o estabelecem validade de fatores comuns."),
    tr("Check independent experimental units and dependence before inference.","Verifique unidades experimentais independentes e depend\u00eancia antes da infer\u00eancia."))
  if(length(groups)<100L) caution <- c(caution,tr("Fewer than 100 resampling units: descriptive flag, not a minimum; assess prospective power and stability.","Menos de 100 unidades de reamostragem: alerta descritivo, n\u00e3o m\u00ednimo; avalie pot\u00eancia prospectiva e estabilidade."))
  if(unit=="case") caution <- c(caution,tr("Case resampling assumes independent rows; independence was not verified.","Reamostragem de casos pressup\u00f5e linhas independentes; independ\u00eancia n\u00e3o verificada."))
  if(R>0L) caution <- c(caution,tr("Percentile HTMT intervals are conditional on defined draws; suppressed below 90% valid or 20 valid draws. Coverage is not guaranteed.","Intervalos percentis de HTMT condicionados a r\u00e9plicas definidas; suprimidos abaixo de 90% v\u00e1lidas ou 20 r\u00e9plicas v\u00e1lidas. Cobertura n\u00e3o garantida."))
  if(R>0L && R<999L) caution <- c(caution,tr("Few bootstrap replicates; evaluate interval stability.","Poucas r\u00e9plicas bootstrap; avalie a estabilidade dos intervalos."))
  for (x in refl) {
    ld <- ma$loadings$loading[ma$loadings$construct==x$name]
    if(any(ld<0,na.rm=TRUE) && any(ld>0,na.rm=TRUE)) caution <- c(caution,paste(x$name,tr("Mixed loading signs; review coding.","Sinais mistos nas cargas; examine a codifica\u00e7\u00e3o.")))
  }
  list(table=do.call(rbind,rows), htmt_intervals=pairs, cross_loadings=ma$cross_loadings,
       cautions=caution, settings=list(lang=lang,R=as.integer(R),seed=seed,level=level,interval="percentile",
       unit=unit,cluster=cluster,n_units=length(groups),n_rows=nrow(d),htmt_ref=htmt_ref,vif_ref=vif_ref))
}
