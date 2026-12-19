#' Conditional predictive uncertainty on an independent test set
#'
#' Holds the training fit and its score scales fixed. Resamples whole test
#' units, not cross-validation folds. Predicts construct scores from observed
#' direct antecedents. Not indicator PLSpredict, CVPAT, a prediction interval
#' for an individual, or uncertainty including training-model estimation.
#' @param fit Converged native fit.
#' @param test Independent external test data frame, with all indicators.
#' @param independent Explicit confirmation that test units were not used in
#'   training, tuning or model selection and are independent between units.
#' @param cluster Optional unit column shared by training and test data; IDs
#'   must be globally unique across training and test sets.
#' @param R Number of bootstrap draws.
#' @param seed Optional random seed.
#' @param level Marginal percentile interval level.
#' @param lang Language of cautions, en or pt.
#' @return List with metric table, held-out scores, draws, settings and cautions.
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
#' # Illustrative split only: in real use the test set must be
#' # independent of training, tuning and model selection.
#' fit_train <- pls_fit(m, d[1:240, ], engine = "native")
#' u <- pls_test_uncertainty(fit_train, d[241:360, ],
#'                           independent = TRUE, R = 99, seed = 1)
#' u$table
#' @export
pls_test_uncertainty <- function(fit, test, independent = FALSE, cluster = NULL,
                                 R = 4999L, seed = NULL, level = .95,
                                 lang = c("en", "pt")) {
  lang <- match.arg(lang); .pls_check_fit(fit)
  if (!isTRUE(independent)) .pls_abort("Explicit independent test-set confirmation is required.")
  if (fit$engine != "native" || !isTRUE(fit$native$converged)) .pls_abort("A converged native fit is required.")
  .pls_uncertainty_args(R, level)
  manifests <- .pls_manifest_names(fit$model)
  if (!is.data.frame(test) || anyDuplicated(names(test)) || !all(manifests %in% names(test)) || nrow(test)<2L)
    .pls_abort("Test data must contain all model indicators and at least two rows.")
  if (!all(vapply(test[manifests], function(z) is.numeric(z) && all(is.finite(z)), logical(1))))
    .pls_abort("Test indicators must be finite numeric values; no automatic exclusions.")
  unit <- .pls_uncertainty_units(test, cluster)
  if (!is.null(cluster)) {
    train_unit <- .pls_uncertainty_units(fit$data, cluster)
    if (length(intersect(unit, train_unit))) .pls_abort("Training and test cluster IDs overlap.")
  }
  ids <- split(seq_len(nrow(test)), unit); G <- length(ids)
  if (G < 2L) .pls_abort("At least two independent test units are required.")
  S <- .pls_apply_scores(fit, test); Tr <- fit$native$scores
  p <- fit$native$paths; targets <- unique(p$to)
  if (!length(targets)) .pls_abort("At least one endogenous construct is required.")
  obs <- lapply(targets, function(t) {
    pp <- p[p$to==t,,drop=FALSE]
    data.frame(construct=t, row=seq_len(nrow(test)), unit=unit,
      observed=S[[t]], predicted=drop(as.matrix(S[,pp$from,drop=FALSE]) %*% pp$estimate),
      baseline=mean(Tr[[t]]), stringsAsFactors=FALSE)
  })
  if (any(vapply(obs, function(o) any(!is.finite(o$observed) | !is.finite(o$predicted) | !is.finite(o$baseline)), logical(1)))) .pls_abort("Nonfinite held-out scores or predictions.")
  names(obs) <- targets
  metric_names <- c("RMSE", "MAE", "Q2_score", "MSE_difference_mean")
  get_test_metrics <- function(idx) unlist(lapply(obs, function(o) {
    err <- o$observed[idx]-o$predicted[idx]; base <- o$observed[idx]-o$baseline[idx]
    den <- sum(base^2)
    c(sqrt(mean(err^2)), mean(abs(err)), if (den>0) 1-sum(err^2)/den else NA_real_, mean(err^2-base^2))
  }), use.names=FALSE)
  theta <- get_test_metrics(seq_len(nrow(test)))
  .pls_st <- .pls_rng_save(); on.exit(.pls_rng_restore(.pls_st), add=TRUE)
  if (!is.null(seed)) set.seed(seed)
  draws <- t(vapply(seq_len(R), function(i) get_test_metrics(unlist(ids[sample.int(G,G,replace=TRUE)],use.names=FALSE)), numeric(length(theta))))
  colnames(draws) <- paste(rep(targets,each=length(metric_names)),rep(metric_names,length(targets)),sep="::")
  tab <- cbind(data.frame(construct=rep(targets,each=length(metric_names)), metric=rep(metric_names,length(targets))),
               .pls_uncertainty_table(theta, draws, level))
  cautions <- if(lang=="pt") c("Incerteza condicional ao ajuste de treino fixo e a unidades de teste independentes e intercambiaveis.",
    "Metricas ponderadas por linha; intervalos marginais, sem incerteza do treinamento ou selecao.",
    "Poucas unidades podem produzir cobertura inadequada; aumentar R nao aumenta N.") else c(
    "Uncertainty conditional on the fixed training fit and independent exchangeable test units.",
    "Row-weighted metrics; marginal intervals exclude training and selection uncertainty.",
    "Few units can yield poor coverage; increasing R does not increase N.")
  structure(list(table=tab, observations=do.call(rbind,obs), draws=draws,
    settings=list(R=R, seed=seed, level=level, cluster=cluster, n_units=G,
                  n_rows=nrow(test), independent=independent, method="conditional external test percentile"),
    cautions=cautions), class="plssem_test_uncertainty")
}

.pls_uncertainty_args <- function(R, level) {
  if (!is.numeric(R) || length(R)!=1L || !is.finite(R) || R<2 || R!=floor(R) || R>.Machine$integer.max)
    .pls_abort("R must be an integer of at least two.")
  if (!is.numeric(level) || length(level)!=1L || !is.finite(level) || level<=0 || level>=1)
    .pls_abort("level must be between zero and one.")
}

.pls_uncertainty_units <- function(data, cluster) {
  if (is.null(cluster)) return(as.character(seq_len(nrow(data))))
  if (!is.character(cluster) || length(cluster)!=1L || is.na(cluster) || !cluster %in% names(data))
    .pls_abort("cluster must name one data column.")
  z <- data[[cluster]]
  if (!is.atomic(z) || !is.null(dim(z)) || anyNA(z) || any(!nzchar(as.character(z)))) .pls_abort("Invalid unit identifiers.")
  as.character(z)
}

.pls_uncertainty_table <- function(theta, draws, level) {
  n <- colSums(is.finite(draws)); fraction <- n/nrow(draws)
  q <- vapply(seq_along(theta), function(j) {
    if (!is.finite(theta[j]) || n[j]<20L || fraction[j]<.9) return(c(NA_real_,NA_real_))
    unname(stats::quantile(draws[is.finite(draws[,j]),j], c((1-level)/2,(1+level)/2), type=7))
  }, numeric(2))
  data.frame(estimate=unname(theta), boot_se=apply(draws,2,function(z) if(sum(is.finite(z))>=2L) stats::sd(z[is.finite(z)]) else NA_real_),
    conf_low=q[1,],conf_high=q[2,],n_valid=n,valid_fraction=fraction,
    interval_status=ifelse(!is.finite(theta),"undefined",ifelse(n<20L | fraction<.9,"insufficient_draws","conditional_percentile")),row.names=NULL)
}

#' Exploratory two-group bootstrap contrasts with shared sign orientation
#'
#' Re-estimates each group separately and aligns group two to group one.
#' Standardized paths are group-specific; sign alignment is not measurement
#' invariance. Percentile ranges are exploratory, not a calibrated MGA test.
#' @param model Model specification.
#' @param data Complete numeric indicator data, with group and optional unit IDs.
#' @param group Name of a two-level grouping column; order is first appearance.
#' @param cluster Optional independent unit column; no unit may cross groups.
#' @param R Number of attempted draws per group.
#' @param seed Optional random seed.
#' @param level Marginal percentile range level.
#' @param lang Language of cautions, en or pt.
#' @return List with exploratory contrasts, group fits, bootstraps and cautions.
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
#' # Small R for a fast example; use many more draws in practice.
#' g <- pls_mga_uncertainty(m, d, group = "system",
#'                          R = 39, seed = 1)
#' g$comparison
#' @export
pls_mga_uncertainty <- function(model, data, group, cluster=NULL, R=4999L,
                                seed=NULL, level=.95, lang=c("en","pt")) {
  lang <- match.arg(lang); .pls_uncertainty_args(R,level)
  .pls_validate_model(model,data)
  g <- .pls_uncertainty_units(data,group)
  if (is.null(group)) .pls_abort("group must name one column.")
  lev <- unique(g); if(length(lev)!=2L) .pls_abort("Exactly two groups are required.")
  u <- .pls_uncertainty_units(data,cluster)
  if(any(vapply(split(g,u),function(z) length(unique(z))!=1L,logical(1)))) .pls_abort("An independent unit crosses groups; paired or blocked comparisons require another design.")
  sizes <- vapply(lev,function(k) length(unique(u[g==k])),integer(1))
  if(any(sizes<2L)) .pls_abort("At least two independent units per group are required.")
  .pls_st <- .pls_rng_save(); on.exit(.pls_rng_restore(.pls_st),add=TRUE)
  if(!is.null(seed)) set.seed(seed)
  fits <- lapply(lev,function(k) pls_fit(model,data[g==k,,drop=FALSE],engine="native",na_action="fail"))
  if(!all(vapply(fits,function(f) isTRUE(f$native$converged),logical(1)))) .pls_abort("Both group fits must converge.")
  seeds <- sample.int(.Machine$integer.max,2L)
  boots <- lapply(seq_along(fits),function(i) pls_bootstrap(fits[[i]],R=R,seed=seeds[i],level=level,
    unit=if(is.null(cluster)) "case" else "cluster",cluster=cluster,min_valid=20L,min_valid_fraction=.9))
  p <- fits[[1]]$native$paths
  keys <- paste0("path::",p$from," -> ",p$to)
  if(!length(keys)) .pls_abort("At least one structural path is required.")
  signs <- .pls_boot_signs(fits[[2]]$native,fits[[1]]$native)
  multiplier <- unname(signs[p$from]*signs[p$to])
  a <- unname(.pls_boot_extract(fits[[1]]$native)[keys]); b <- unname(.pls_boot_extract(fits[[2]]$native)[keys])*multiplier
  d <- boots[[1]]$draws[,keys,drop=FALSE]-sweep(boots[[2]]$draws[,keys,drop=FALSE],2,multiplier,"*")
  tab <- cbind(data.frame(path=sub("^path::","",keys),group1=lev[1],group2=lev[2],estimate1=a,estimate2=b),.pls_uncertainty_table(a-b,d,level))
  names(tab)[names(tab)=="estimate"] <- "difference"
  names(tab)[names(tab)=="conf_low"] <- "resample_low"
  names(tab)[names(tab)=="conf_high"] <- "resample_high"
  tab$interval_status[tab$interval_status=="conditional_percentile"] <- "exploratory_percentile"
  cautions <- if(lang=="pt") c("Contrastes exploratorios; orientacao comum nao comprova invariancia de medicao (MICOM).", "Grupos independentes, coeficientes padronizados em escalas proprias; sem teste P ou ajuste multiplicidade.","Poucas unidades podem produzir resultados instaveis.") else c("Exploratory contrasts; common orientation does not establish measurement invariance (MICOM).","Independent groups, group-specific standardized coefficients; no p-value or multiplicity adjustment.","Few units may yield unstable results.")
  structure(list(comparison=tab, groups=lev, fits=stats::setNames(fits,lev),bootstraps=stats::setNames(boots,lev),draws=d,
    settings=list(R=R,seed=seed,group_seeds=seeds,level=level,cluster=cluster,n_units=stats::setNames(sizes,lev),orientation=signs),cautions=cautions),class="plssem_mga_uncertainty")
}
