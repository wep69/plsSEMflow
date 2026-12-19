# Prediction ----------------------------------------------------------------

.pls_apply_scores <- function(fit, newdata) {
  pre <- fit$native$preprocessing
  manifests <- names(pre$center)
  .pls_check_numeric(newdata, manifests)
  X <- as.matrix(newdata[, manifests, drop = FALSE])
  if(any(!is.finite(X))) .pls_abort("Prediction requires complete finite indicators; no implicit imputation.")
  X <- sweep(sweep(X, 2, pre$center, "-"), 2, pre$scale, "/")
  if(any(!is.finite(X))) .pls_abort("Nonfinite indicators after training-based scaling.")
  cs <- fit$model$measurement$constructs
  S <- matrix(NA_real_, nrow(X), length(cs), dimnames = list(NULL, vapply(cs, `[[`, character(1), "name")))
  for (j in seq_along(cs)) {
    wtab <- fit$native$weights[fit$native$weights$construct == cs[[j]]$name, ]
    w <- stats::setNames(wtab$weight, wtab$indicator)
    if (is.null(pre$score_scale)) .pls_abort("Fit lacks training score scales; refit using the current version.")
    S[,j] <- (drop(X[, names(w), drop=FALSE] %*% w) - pre$score_center[cs[[j]]$name]) / pre$score_scale[cs[[j]]$name]
  }
  as.data.frame(S)
}

#' Cross-validated construct prediction
#'
#' Native prediction targets standardized construct scores using direct
#' antecedents and a manifest-level linear benchmark. It is not full
#' indicator-level PLSpredict. Q2_score compares pooled squared errors with
#' training-mean predictions. With cluster, folds keep entire units together.
#'
#' @param fit Native fitted model.
#' @param folds Number of folds.
#' @param repeats Number of repeated random fold assignments.
#' @param seed Optional seed.
#' @param cluster Optional independent-unit column in native analysis data.
#' @param lang Language of interpretive text, en or pt.
#' @return Prediction metrics at the construct-score level, fold assignments and cautions.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' pred <- pls_predict(fit, folds = 5L, repeats = 2L, seed = 1L)
#' pred$summary
#' pred_pt <- pls_predict(fit, folds = 5L, repeats = 2L, seed = 1L, lang = "pt")
#' pred_pt$cautions
#' @export
pls_predict <- function(fit, folds = 10L, repeats = 10L, seed = NULL, cluster = NULL, lang = c("en", "pt")) {
  .pls_check_fit(fit); lang <- match.arg(lang)
  tr_text <- function(en,pt) if(lang=="pt") pt else en
  if (fit$engine == "cSEM") {
    if (!is.null(cluster)) .pls_abort("Grouped folds are only implemented for native prediction.")
    return(stats::predict(fit$backend))
  }
  if (fit$engine != "native") .pls_abort("Unified prediction currently supports native and cSEM engines.")
  data <- fit$native$data_used
  n <- nrow(data)
  if (!isTRUE(fit$native$converged)) .pls_abort("Prediction requires a converged native fit.")
  if (is.null(cluster)) group <- as.character(seq_len(n)) else {
    if (!is.character(cluster) || length(cluster)!=1L || is.na(cluster) || !cluster %in% names(data)) .pls_abort("cluster must name an analysis-data column.")
    g <- data[[cluster]]
    if (!is.atomic(g) || !is.null(dim(g)) || anyNA(g) || any(!nzchar(as.character(g)))) .pls_abort("Invalid cluster identifiers.")
    group <- as.character(g)
  }
  groups <- unique(group); G <- length(groups)
  if (!is.numeric(folds) || length(folds) != 1L || !is.finite(folds) || folds != floor(folds) || folds < 2 || folds > G) .pls_abort("folds must be an integer between 2 and the number of independent fold units.")
  if (!is.numeric(repeats) || length(repeats) != 1L || !is.finite(repeats) || repeats != floor(repeats) || repeats < 1 || repeats > .Machine$integer.max) .pls_abort("repeats must be a positive integer.")
  if (n - ceiling(n / folds) < 3L) .pls_abort("Too few training observations per fold.")
  .pls_st <- .pls_rng_save(); on.exit(.pls_rng_restore(.pls_st), add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  targets <- .pls_endogenous(fit$model); rows <- list(); details <- list(); rr <- 0L
  if (!length(targets)) .pls_abort("Prediction requires endogenous constructs.")
  assignments <- vector("list",repeats)
  for (r in seq_len(repeats)) {
    fold_id <- sample(rep(seq_len(folds), length.out = G))[match(group,groups)]
    assignments[[r]] <- data.frame(rep=r,row=fit$native$preprocessing$rows_used,unit=group,fold=fold_id)
    for (k in seq_len(folds)) {
      tr <- which(fold_id != k); te <- which(fold_id == k)
      if(length(tr)<3L) .pls_abort("Too few training rows in grouped fold.")
      ftr <- do.call(.pls_native_fit, c(list(model=fit$model, data=data[tr,,drop=FALSE]), fit$native$settings))
      if (!isTRUE(ftr$converged)) .pls_abort("Training fold did not converge.")
      fobj <- structure(list(model=fit$model,data=data[tr,,drop=FALSE],engine="native",native=ftr),class="plssem_fit")
      Str <- ftr$scores; Ste <- .pls_apply_scores(fobj, data[te,,drop=FALSE])
      # Reference outcome scores use a model fitted on all training weights applied to test indicators.
      for (to in targets) {
        from <- ftr$paths$from[ftr$paths$to == to]
        b <- ftr$paths$estimate[ftr$paths$to == to]
        pred <- drop(as.matrix(Ste[,from,drop=FALSE]) %*% b)
        obs <- Ste[[to]]
        # Manifest-level linear benchmark for the same construct-score target.
        cs <- fit$model$measurement$constructs
        manifests <- unique(unlist(lapply(Filter(function(z) z$name %in% from, cs), `[[`, "indicators")))
        Xtr <- cbind(1, as.matrix(data[tr, manifests, drop=FALSE]))
        Xte <- cbind(1, as.matrix(data[te, manifests, drop=FALSE]))
        lmfit <- stats::lm.fit(Xtr, Str[[to]])
        benchmark_ok <- lmfit$rank == ncol(Xtr) && nrow(Xtr)>ncol(Xtr)
        lmp <- if(benchmark_ok) drop(Xte %*% lmfit$coefficients) else rep(NA_real_,length(te))
        sse <- sum((obs-pred)^2); sse_mean <- sum((obs-mean(Str[[to]]))^2)
        rr <- rr+1L
        details[[rr]] <- data.frame(rep=r,fold=k,construct=to,row=fit$native$preprocessing$rows_used[te],unit=group[te],observed=obs,predicted=pred,linear=lmp,stringsAsFactors=FALSE)
        rows[[rr]] <- data.frame(rep=r,fold=k,construct=to,
          n_test=length(te), SSE=sse, SSE_mean=sse_mean, benchmark_ok=benchmark_ok,
          RMSE=sqrt(mean((obs-pred)^2)), MAE=mean(abs(obs-pred)),
          LM_RMSE=sqrt(mean((obs-lmp)^2)), LM_MAE=mean(abs(obs-lmp)), stringsAsFactors=FALSE)
      }
    }
  }
  raw <- do.call(rbind, rows)
  # Keep legacy mean-of-fold metrics; do not discard rows when benchmark fails.
  summary <- do.call(rbind,lapply(targets,function(t) {
    a <- raw[raw$construct==t,,drop=FALSE]; denom <- sum(a$SSE_mean)
    data.frame(construct=t,RMSE=mean(a$RMSE),MAE=mean(a$MAE),
      LM_RMSE=mean(a$LM_RMSE),LM_MAE=mean(a$LM_MAE),
      Q2_score=if(is.finite(denom) && denom>0) 1-sum(a$SSE)/denom else NA_real_,
      pooled_RMSE=sqrt(sum(a$SSE)/sum(a$n_test)),benchmark_valid_fraction=mean(a$benchmark_ok))
  }))
  summary$better_RMSE <- summary$RMSE < summary$LM_RMSE
  summary$better_MAE <- summary$MAE < summary$LM_MAE
  summary$interpretation <- vapply(summary$Q2_score,function(q) if(!is.finite(q)) tr_text("Mean benchmark undefined.","Refer\u00eancia da m\u00e9dia indefinida.") else if(q>0) tr_text("Lower pooled squared error than training mean.","Erro quadr\u00e1tico agregado menor que o da m\u00e9dia de treino.") else tr_text("No improvement over training mean.","Sem melhora sobre a m\u00e9dia de treino."),character(1))
  cautions <- c(tr_text("Conditional construct-score prediction using observed direct antecedents; not indicator-level PLSpredict or blindfolding.","Predi\u00e7\u00e3o condicional de escores com antecedentes diretos observados; n\u00e3o \u00e9 PLSpredict de indicadores nem blindfolding."),
    tr_text("Scores and scaling are estimated within each training fold; Q2_score pools errors on fold-specific standardized scales.","Escores e escalas estimados em cada treino; Q2_score agrega erros em escalas padronizadas espec\u00edficas das parti\u00e7\u00f5es."))
  if(length(fit$native$preprocessing$rows_omitted)) cautions <- c(cautions,tr_text("Prediction is conditional on the original complete-case analysis sample; no imputation or external-data validation.","Predi\u00e7\u00e3o condicionada \u00e0 amostra original de casos completos; sem imputa\u00e7\u00e3o ou valida\u00e7\u00e3o externa."))
  if(is.null(cluster)) cautions <- c(cautions,tr_text("Row independence not verified.","Independ\u00eancia das linhas n\u00e3o verificada."))
  if(G<100L) cautions <- c(cautions,tr_text("Few units; repeated folds are dependent and do not create more independent observations.","Poucas unidades; parti\u00e7\u00f5es repetidas s\u00e3o dependentes e n\u00e3o criam observa\u00e7\u00f5es independentes."))
  if(any(!raw$benchmark_ok)) cautions <- c(cautions,tr_text("Linear benchmark unavailable in at least one fold; no complete comparison for affected targets.","Refer\u00eancia linear indispon\u00edvel em pelo menos uma parti\u00e7\u00e3o; compara\u00e7\u00e3o incompleta para os alvos afetados."))
  structure(list(summary=summary, folds=raw, observations=do.call(rbind,details), assignments=do.call(rbind,assignments), cautions=cautions, settings=list(folds=folds,repeats=repeats,seed=seed,cluster=cluster,n_units=G,lang=lang,target="construct scores", benchmark="manifest-level linear regression", approach="direct antecedents")), class="plssem_prediction")
}

#' Print prediction results
#'
#' Prints the cross-validated prediction summary table.
#' @param x Prediction object.
#' @param ... Unused.
#' @return The prediction object `x`, invisibly.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' pred <- pls_predict(fit, folds = 5L, repeats = 2L, seed = 1L)
#' print(pred)
#' @export
print.plssem_prediction <- function(x, ...) { print(x$summary, row.names=FALSE); invisible(x) }
