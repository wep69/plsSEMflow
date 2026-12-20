# Predictive model selection and conditional (moderated) mediation ----------
# Native implementation from the published definitions: Sharma, Sarstedt,
# Shmueli, Kim and Thiele (2019) and Sharma, Shmueli, Sarstedt, Danks and Ray
# (2021) BIC / Geweke-Meese criteria per structural equation; Liengaard et al.
# (2021) CVPAT only through the cSEM adapter (Suggests); Preacher, Rucker and
# Hayes (2007) conditional indirect effects and index of moderated mediation
# in a declared two-stage score formulation, because the native engine does
# not estimate latent interactions. No code from GPL engines is used.

.pls_ms_int <- function(v, nm, lo, hi = .Machine$integer.max) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v != floor(v) ||
      v < lo || v > hi)
    .pls_abort(nm, " must be an integer between ", lo, " and ", hi, ".")
  as.integer(v)
}

.pls_ms_seed <- function(seed) {
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
                         !is.finite(seed)))
    .pls_abort("seed must be NULL or one finite number.")
  invisible(TRUE)
}

.pls_construct_block <- function(model, name) {
  cs <- model$measurement$constructs
  idx <- match(name, vapply(cs, `[[`, character(1), "name"))
  if (is.na(idx)) return(NULL)
  cs[[idx]]
}

# Saturated reference model for the Geweke-Meese criterion: union of the
# candidate constructs (shared constructs must keep identical blocks), a
# fully recursive structure among the saturated predictors in union order,
# and every saturated predictor pointing into the target. The saturated
# predictors default to the constructs preceding the target in union order,
# which is the saturated structural model of Sharma et al. (2019).
.pls_ms_saturated <- function(fits, target, saturated_predictors, data) {
  union_order <- character()
  blocks <- list()
  for (f in fits) {
    for (cst in f$model$measurement$constructs) {
      if (!cst$name %in% union_order) {
        union_order <- c(union_order, cst$name)
        blocks[[cst$name]] <- cst
      } else {
        prev <- blocks[[cst$name]]
        if (!identical(sort(prev$indicators), sort(cst$indicators)) ||
            !identical(prev$mode, cst$mode) ||
            !identical(prev$type, cst$type))
          .pls_abort("Construct '", cst$name, "' has different measurement ",
                     "blocks across candidate models; the Geweke-Meese ",
                     "saturated reference needs one declared block per ",
                     "construct. Harmonize the blocks or drop \"gm\" from ",
                     "criteria.")
      }
    }
  }
  if (is.null(saturated_predictors)) {
    pos <- match(target, union_order)
    saturated_predictors <- if (pos > 1L) union_order[seq_len(pos - 1L)]
                           else character()
  } else {
    if (!is.character(saturated_predictors) ||
        anyDuplicated(saturated_predictors) ||
        !all(saturated_predictors %in% union_order) ||
        target %in% saturated_predictors)
      .pls_abort("saturated_predictors must name distinct constructs from ",
                 "the candidate models other than the target. Available: ",
                 paste(setdiff(union_order, target), collapse = ", "), ".")
    saturated_predictors <- union_order[union_order %in% saturated_predictors]
  }
  keep <- c(saturated_predictors, target)
  rels <- list()
  if (length(saturated_predictors) > 1L)
    for (i in seq_len(length(saturated_predictors) - 1L))
      for (j in (i + 1L):length(saturated_predictors))
        rels[[length(rels) + 1L]] <- pls_path(saturated_predictors[i],
                                               saturated_predictors[j])
  for (p in saturated_predictors)
    rels[[length(rels) + 1L]] <- pls_path(p, target)
  model_sat <- pls_model(
    do.call(pls_measurement, unname(blocks[keep])),
    do.call(pls_structural, rels))
  settings <- fits[[1L]]$native$settings
  fit_sat <- tryCatch(
    do.call(.pls_native_fit,
            c(list(model = model_sat, data = data), settings)),
    error = function(e) .pls_abort(
      "The Geweke-Meese saturated reference model could not be estimated: ",
      conditionMessage(e), " Declare saturated_predictors explicitly or ",
      "drop \"gm\" from criteria."))
  if (!isTRUE(fit_sat$converged))
    .pls_abort("The Geweke-Meese saturated reference model did not ",
               "converge; declare saturated_predictors explicitly or drop ",
               "\"gm\" from criteria.")
  r2_sat <- unname(fit_sat$r2[target])
  mse_sat <- if (length(saturated_predictors)) 1 - r2_sat else 1
  if (!is.finite(mse_sat) || mse_sat <= .Machine$double.eps)
    .pls_abort("The Geweke-Meese saturated reference fits the target ",
               "perfectly (MSE_sat = 0); the criterion is undefined. ",
               "Declare a smaller saturated_predictors set.")
  list(predictors = saturated_predictors, r2 = if (length(saturated_predictors)) r2_sat else 0,
       mse = mse_sat, model = model_sat)
}

# Paired native score loss: identical fold assignments for every candidate,
# refit per training fold, target score applied to the held-out rows and
# predicted from its direct antecedents. This is construct-score loss, not
# indicator-level CVPAT or PLSpredict.
.pls_ms_score_loss <- function(fits, model_names, target, data, folds,
                               repeats, cluster) {
  n <- nrow(data)
  if (is.null(cluster)) {
    group <- as.character(seq_len(n))
  } else {
    if (!is.character(cluster) || length(cluster) != 1L || is.na(cluster) ||
        !cluster %in% names(data))
      .pls_abort("cluster must name one column of the analysis data. ",
                 "Available: ", paste(names(data), collapse = ", "), ".")
    g <- data[[cluster]]
    if (!is.atomic(g) || !is.null(dim(g)) || anyNA(g) ||
        any(!nzchar(as.character(g))))
      .pls_abort("cluster column '", cluster, "' has invalid identifiers.")
    group <- as.character(g)
  }
  groups <- unique(group); G <- length(groups)
  if (folds > G)
    .pls_abort("folds must not exceed the number of independent fold ",
               "units (", G, "); reduce folds or drop cluster.")
  loss <- matrix(0, n, length(fits), dimnames = list(NULL, model_names))
  abserr <- loss
  assignments <- vector("list", repeats)
  for (r in seq_len(repeats)) {
    fold_id <- sample(rep(seq_len(folds), length.out = G))[match(group, groups)]
    assignments[[r]] <- data.frame(rep = r, row = seq_len(n), unit = group,
                                   fold = fold_id, stringsAsFactors = FALSE)
    for (k in seq_len(folds)) {
      tr <- which(fold_id != k); te <- which(fold_id == k)
      if (length(tr) < 3L)
        .pls_abort("Too few training rows in a grouped fold; reduce folds.")
      for (i in seq_along(fits)) {
        f <- fits[[i]]
        ftr <- tryCatch(
          do.call(.pls_native_fit,
                  c(list(model = f$model, data = data[tr, , drop = FALSE]),
                    f$native$settings)),
          error = function(e) .pls_abort(
            "Score-loss refit failed for model '", model_names[i],
            "' (repeat ", r, ", fold ", k, "): ", conditionMessage(e),
            " Reduce folds or simplify the candidate."))
        if (!isTRUE(ftr$converged))
          .pls_abort("Score-loss refit did not converge for model '",
                     model_names[i], "' (repeat ", r, ", fold ", k, ").")
        fobj <- structure(list(model = f$model,
                               data = data[tr, , drop = FALSE],
                               engine = "native", native = ftr),
                          class = "plssem_fit")
        Ste <- .pls_apply_scores(fobj, data[te, , drop = FALSE])
        from <- ftr$paths$from[ftr$paths$to == target]
        b <- ftr$paths$estimate[ftr$paths$to == target]
        pred <- if (length(from))
          drop(as.matrix(Ste[, from, drop = FALSE]) %*% b)
        else rep(0, length(te))
        err <- Ste[[target]] - pred
        loss[te, i] <- loss[te, i] + err^2
        abserr[te, i] <- abserr[te, i] + abs(err)
      }
    }
  }
  list(loss = loss / repeats, abserr = abserr / repeats,
       assignments = do.call(rbind, assignments), n_units = G)
}

#' Predictive model selection among candidate PLS-SEM models
#'
#' Compares candidate native fits for one target construct with the
#' prediction-oriented criteria of Sharma et al. (2019, 2021): the Bayesian
#' information criterion (BIC) and the Geweke-Meese criterion (GM) of the
#' target structural equation, Akaike weights derived from BIC differences,
#' a paired native construct-score loss from repeated cross-validation, and,
#' for exactly two candidates, the indicator-level cross-validated
#' predictive ability test (CVPAT, Liengaard et al., 2021) through the cSEM
#' adapter. All candidates must be estimated on the same rows and declare
#' the same target construct with the same measurement block.
#'
#' @param fits Named list of at least two converged native fits
#'   (`engine = "native"`). Names label the candidates in the table;
#'   unnamed lists are labelled `model_1`, `model_2`, and so on.
#' @param target Target construct name, present with an identical
#'   measurement block in every candidate. `NULL` resolves only when the
#'   candidates share exactly one sink construct (endogenous with no
#'   successors); otherwise declare `target` explicitly.
#' @param criteria Criteria to compute: `"bic"`, `"gm"`, `"akaike"`
#'   (Akaike weights from BIC differences), `"score_loss"` (paired native
#'   construct-score cross-validation loss; not CVPAT and not
#'   indicator-level PLSpredict), and `"cvpat_csem"` (CVPAT through cSEM,
#'   exactly two candidates). Requesting `"akaike"` also computes BIC.
#' @param folds Cross-validation folds for `"score_loss"` and
#'   `"cvpat_csem"`.
#' @param repeats Repeated fold assignments for `"score_loss"`.
#' @param seed Optional seed; the caller's RNG state is restored. The seed
#'   actually used for CVPAT is recorded in `$settings`.
#' @param cluster Optional independent-unit column of the analysis data;
#'   score-loss folds keep whole units together.
#' @param saturated_predictors Predictors of the Geweke-Meese saturated
#'   reference model. Default: constructs preceding the target in the
#'   order they first appear across candidates. Shared constructs must
#'   keep identical measurement blocks across candidates.
#' @param cvpat_approach Prediction approach passed to
#'   `cSEM::testCVPAT()` (`.approach_predict`).
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @param ... Passed to `cSEM::testCVPAT()`; only allowed with
#'   `criteria` containing `"cvpat_csem"`.
#' @return A `plssem_model_select` object: `$table` (one row per candidate:
#'   direct predictors of the target, `k`, `r2`, `sse`, the requested
#'   criteria, differences to the best candidate, Akaike weights, ranks,
#'   and cross-validated score-loss summaries; unrounded), `$pairwise`
#'   (paired score-loss differences, or `NULL`), `$cvpat` (CVPAT result
#'   table, or `NULL`), `$saturated` (Geweke-Meese reference, or `NULL`),
#'   `$selected` (best candidate per criterion), `$cautions`, and
#'   `$settings`.
#' @details For the target equation with `p` direct predictors, `k = p + 1`,
#'   residual sum of squares `SSE` on the standardized construct scores,
#'   and `n` observations, `BIC = n * log(SSE / n) + k * log(n)` and
#'   `GM = SSE / MSE_sat + k * log(n)`, where `MSE_sat = 1 - R2_sat` comes
#'   from a saturated reference model that regresses the target on
#'   `saturated_predictors` (refitted natively; see `$saturated`). Akaike
#'   weights are proportional to `exp(-delta_BIC / 2)` and are relative to
#'   the declared candidate set only. A candidate with no direct predictor
#'   of the target is the intercept-only model (`p = 0`). The score loss
#'   reuses identical folds for every candidate, refits each candidate per
#'   training fold, and predicts the held-out target score from its direct
#'   antecedents; its paired differences use a paired t approximation over
#'   observations. CVPAT instead re-estimates the two candidates with cSEM
#'   on the same analysis rows and tests indicator-level predictive loss
#'   over all endogenous constructs, not only the target; a positive
#'   statistic favours the first candidate, a negative statistic the
#'   second. Predictive selection among pre-declared alternatives is not
#'   theoretical confirmation.
#' @references
#' Sharma, P. N., Sarstedt, M., Shmueli, G., Kim, K. H., & Thiele, K. O.
#' (2019). PLS-based model selection: The role of alternative explanations
#' in information systems research. Journal of the Association for
#' Information Systems, 20(4), 346-397. doi:10.17005/1jais.00538
#'
#' Sharma, P. N., Shmueli, G., Sarstedt, M., Danks, N., & Ray, S. (2021).
#' Prediction-oriented model selection in partial least squares path
#' modeling. Decision Sciences, 52(3), 567-607. doi:10.1111/deci.12329
#'
#' Liengaard, B. D., Sharma, P. N., Hult, G. T. M., Jensen, M. B.,
#' Sarstedt, M., Hair, J. F., & Ringle, C. M. (2021). Prediction: Coveted,
#' yet forsaken? Introducing a cross-validated predictive ability test in
#' partial least squares path modeling. Decision Sciences, 52(2), 362-392.
#'
#' Geweke, J., & Meese, R. (1981). Estimating regression models of finite
#' but unknown order. International Economic Review, 22(1), 55-70.
#' @examples
#' # 1. Agronomic: three explanations of yield on the same data and target.
#' d <- pls_data("soil_crop")
#' meas <- pls_measurement(
#'   pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'   pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'   pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index")))
#' fits <- list(
#'   mediation = pls_fit(pls_model(meas, pls_structural(
#'     pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))), d,
#'     engine = "native"),
#'   full = pls_fit(pls_model(meas, pls_structural(
#'     pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"),
#'     pls_path("SOIL", "YIELD"))), d, engine = "native"),
#'   direct_only = pls_fit(pls_model(meas, pls_structural(
#'     pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"))), d,
#'     engine = "native"))
#' sel <- pls_model_select(fits, target = "YIELD", folds = 5L, repeats = 2L,
#'                         seed = 1L)
#' sel$table
#' sel$selected
#' sel$pairwise
#'
#' # 2. Known truth: the true model against under- and over-specified ones.
#' set.seed(7)
#' n <- 300
#' x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n)
#' sim <- data.frame(x1 = x1, x2 = x2, x3 = x3,
#'                   y = 0.5 * x1 + 0.4 * x2 + rnorm(n, sd = 0.77))
#' meas_sim <- pls_measurement(pls_reflective("X1", "x1"),
#'                             pls_reflective("X2", "x2"),
#'                             pls_reflective("X3", "x3"),
#'                             pls_reflective("Y", "y"))
#' fits_sim <- list(
#'   true = pls_fit(pls_model(meas_sim, pls_structural(
#'     pls_path("X1", "Y"), pls_path("X2", "Y"))), sim, engine = "native"),
#'   under = pls_fit(pls_model(meas_sim, pls_structural(
#'     pls_path("X1", "Y"))), sim, engine = "native"),
#'   over = pls_fit(pls_model(meas_sim, pls_structural(
#'     pls_path("X1", "Y"), pls_path("X2", "Y"), pls_path("X3", "Y"))),
#'     sim, engine = "native"))
#' pls_model_select(fits_sim, target = "Y",
#'                  criteria = c("bic", "gm", "akaike"))$table
#'
#' # 3. Integration: indicator-level CVPAT through cSEM, cautions in pt.
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   sel_cvpat <- pls_model_select(fits[c("mediation", "full")],
#'                                 target = "YIELD",
#'                                 criteria = c("bic", "cvpat_csem"),
#'                                 folds = 5L, seed = 1L, lang = "pt")
#'   sel_cvpat$cvpat
#'   sel_cvpat$cautions
#' }
#' @export
pls_model_select <- function(fits, target = NULL,
                             criteria = c("bic", "gm", "akaike",
                                          "score_loss"),
                             folds = 10L, repeats = 10L, seed = NULL,
                             cluster = NULL, saturated_predictors = NULL,
                             cvpat_approach = c("earliest", "direct"),
                             lang = c("en", "pt"), ...) {
  lang <- match.arg(lang)
  cvpat_approach <- match.arg(cvpat_approach)
  tx <- function(en, pt) if (lang == "pt") pt else en
  dots <- list(...)
  if (!is.list(fits) || inherits(fits, "plssem_fit") || length(fits) < 2L)
    .pls_abort("fits must be a list of at least two candidate native fits, ",
               "for example list(mediation = fit1, full = fit2).")
  model_names <- names(fits)
  if (is.null(model_names)) model_names <- paste0("model_", seq_along(fits))
  empty <- !nzchar(model_names)
  if (any(empty)) model_names[empty] <- paste0("model_", which(empty))
  if (anyDuplicated(model_names))
    .pls_abort("Candidate names in fits must be unique; rename the list ",
               "elements so the selection table is unambiguous.")
  for (i in seq_along(fits)) {
    .pls_check_fit(fits[[i]])
    if (!identical(fits[[i]]$engine, "native") ||
        !isTRUE(fits[[i]]$native$converged))
      .pls_abort("Candidate '", model_names[i], "' is not a converged ",
                 "native fit; pls_model_select() compares native fits on ",
                 "the same data and target (CVPAT re-estimates with cSEM ",
                 "only when criteria includes \"cvpat_csem\").")
  }
  allowed <- c("bic", "gm", "akaike", "score_loss", "cvpat_csem")
  if (!is.character(criteria) || !length(criteria) ||
      anyDuplicated(criteria) || !all(criteria %in% allowed))
    .pls_abort("criteria must contain distinct values from: ",
               paste(allowed, collapse = ", "),
               ". Native score loss is labelled \"score_loss\", never ",
               "CVPAT; indicator-level CVPAT is \"cvpat_csem\".")
  if (length(dots) && !"cvpat_csem" %in% criteria)
    .pls_abort("... is only passed to cSEM::testCVPAT(); add ",
               "\"cvpat_csem\" to criteria or drop the extra arguments.")
  if (any(names(dots) %in% c(".seed", ".cv_folds", ".approach_predict")))
    .pls_abort("Do not pass .seed, .cv_folds, or .approach_predict in ...; ",
               "use seed, folds, and cvpat_approach so the settings are ",
               "recorded.")
  if ("cvpat_csem" %in% criteria && length(fits) != 2L)
    .pls_abort("CVPAT compares exactly two models; fits has ",
               length(fits), " candidates. Run pairwise ",
               "pls_model_select() calls with criteria = \"cvpat_csem\", ",
               "or use \"score_loss\" for more than two candidates.")
  folds <- .pls_ms_int(folds, "folds", 2L)
  repeats <- .pls_ms_int(repeats, "repeats", 1L)
  .pls_ms_seed(seed)

  # Same rows and same indicator values in every candidate.
  ref <- fits[[1L]]
  rows_ref <- ref$native$preprocessing$rows_used
  data <- ref$native$data_used
  all_indicators <- unique(unlist(lapply(
    fits, function(f) .pls_manifest_names(f$model)), use.names = FALSE))
  for (i in seq_along(fits)) {
    f <- fits[[i]]
    if (!identical(f$native$preprocessing$rows_used, rows_ref))
      .pls_abort("Candidate '", model_names[i], "' was estimated on ",
                 "different rows than candidate '", model_names[1L],
                 "'; predictive selection requires the same data. Refit ",
                 "every candidate on the same rows (check missing-data ",
                 "omission) before comparing.")
    missing_cols <- setdiff(all_indicators, names(f$native$data_used))
    if (length(missing_cols))
      .pls_abort("Candidate '", model_names[i], "' analysis data lack ",
                 "indicator column(s) used by another candidate: ",
                 paste(missing_cols, collapse = ", "),
                 ". Refit every candidate on the same data frame.")
    for (col in all_indicators) {
      a <- data[[col]]; b <- f$native$data_used[[col]]
      if (!isTRUE(all.equal(as.numeric(a), as.numeric(b),
                            tolerance = 0, check.attributes = FALSE)))
        .pls_abort("Candidate '", model_names[i], "' has different values ",
                   "in indicator '", col, "' than candidate '",
                   model_names[1L], "'; predictive selection requires ",
                   "the same data in the same row order.")
    }
  }
  n <- nrow(data)

  # Same target, same target measurement block.
  if (is.null(target)) {
    sinks <- lapply(fits, function(f) {
      p <- .pls_paths_df(f$model)
      setdiff(unique(p$to), unique(p$from))
    })
    common <- Reduce(intersect, sinks)
    if (length(common) != 1L)
      .pls_abort("target could not be resolved uniquely (common sink ",
                 "constructs: ",
                 if (length(common)) paste(common, collapse = ", ")
                 else "none",
                 "); declare target explicitly, the same construct in ",
                 "every candidate.")
    target <- common
  }
  if (!.pls_names_valid(target, scalar = TRUE))
    .pls_abort("target must name one construct present in every candidate.")
  target_block <- NULL
  for (i in seq_along(fits)) {
    blk <- .pls_construct_block(fits[[i]]$model, target)
    if (is.null(blk))
      .pls_abort("Target '", target, "' is not a construct of candidate '",
                 model_names[i], "'. Available: ",
                 paste(.pls_construct_names(fits[[i]]$model),
                       collapse = ", "),
                 ". Declare the same target in every candidate.")
    if (is.null(target_block)) {
      target_block <- blk
    } else if (!identical(sort(target_block$indicators),
                          sort(blk$indicators)) ||
               !identical(target_block$mode, blk$mode) ||
               !identical(target_block$type, blk$type)) {
      .pls_abort("Target '", target, "' has different measurement blocks ",
                 "across candidates; score-based criteria would compare ",
                 "different target scores. Harmonize the target block ",
                 "before selecting.")
    }
  }

  predictors <- lapply(fits, function(f)
    unique(f$native$paths$from[f$native$paths$to == target]))
  rows <- lapply(seq_along(fits), function(i) {
    f <- fits[[i]]; from <- predictors[[i]]
    y <- f$native$scores[[target]]
    if (length(from)) {
      b <- f$native$paths$estimate[match(
        paste(from, target),
        paste(f$native$paths$from, f$native$paths$to))]
      sse <- sum((y - drop(as.matrix(
        f$native$scores[, from, drop = FALSE]) %*% b))^2)
    } else {
      sse <- sum((y - mean(y))^2)
    }
    data.frame(model = model_names[i],
               predictors = if (length(from)) paste(from, collapse = ", ")
                            else "(intercept only)",
               n_predictors = length(from), k = length(from) + 1L, n = n,
               r2 = 1 - sse / sum((y - mean(y))^2), sse = sse,
               stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows); rownames(table) <- NULL
  if (any(!is.finite(table$sse)) || any(table$sse <= 0))
    .pls_abort("A candidate fits the target score perfectly (SSE = 0); ",
               "information criteria are undefined.")

  st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
  if (!is.null(seed)) set.seed(seed)

  saturated <- NULL
  if ("gm" %in% criteria)
    saturated <- .pls_ms_saturated(fits, target, saturated_predictors, data)
  if (any(c("bic", "akaike") %in% criteria)) {
    table$bic <- n * log(table$sse / n) + table$k * log(n)
    table$delta_bic <- table$bic - min(table$bic)
    table$rank_bic <- rank(table$bic, ties.method = "min")
  }
  if ("akaike" %in% criteria) {
    w <- exp(-0.5 * table$delta_bic)
    table$akaike_weight <- w / sum(w)
  }
  if ("gm" %in% criteria) {
    table$gm <- table$sse / saturated$mse + table$k * log(n)
    table$delta_gm <- table$gm - min(table$gm)
    table$rank_gm <- rank(table$gm, ties.method = "min")
  }

  pairwise <- NULL; score_loss <- NULL
  if ("score_loss" %in% criteria) {
    score_loss <- .pls_ms_score_loss(fits, model_names, target, data,
                                     folds, repeats, cluster)
    table$cv_score_loss <- colMeans(score_loss$loss)
    table$cv_score_rmse <- sqrt(table$cv_score_loss)
    table$cv_score_mae <- colMeans(score_loss$abserr)
    table$delta_score_loss <- table$cv_score_loss - min(table$cv_score_loss)
    table$rank_score_loss <- rank(table$cv_score_loss, ties.method = "min")
    pairs <- utils::combn(seq_along(fits), 2L, simplify = FALSE)
    pairwise <- do.call(rbind, lapply(pairs, function(pr) {
      d <- score_loss$loss[, pr[1L]] - score_loss$loss[, pr[2L]]
      md <- mean(d); se <- stats::sd(d) / sqrt(n)
      tstat <- if (is.finite(se) && se > 0) md / se else NA_real_
      data.frame(model_1 = model_names[pr[1L]],
                 model_2 = model_names[pr[2L]],
                 mean_loss_diff_1_minus_2 = md, se = se, t = tstat,
                 df = n - 1L,
                 p_value = if (is.finite(tstat))
                   2 * stats::pt(-abs(tstat), df = n - 1L) else NA_real_,
                 stringsAsFactors = FALSE)
    }))
    rownames(pairwise) <- NULL
  }

  cvpat <- NULL; cvpat_seed <- NULL; cvpat_version <- NULL
  if ("cvpat_csem" %in% criteria) {
    .pls_require("cSEM", "for indicator-level CVPAT model comparison.")
    cvpat_seed <- if (!is.null(seed)) as.integer(seed)
                  else sample.int(1000000L, 1L)
    refits <- lapply(seq_along(fits), function(i) {
      tryCatch(pls_fit(fits[[i]]$model, data, engine = "cSEM"),
               error = function(e) .pls_abort(
                 "CVPAT re-estimation with cSEM failed for candidate '",
                 model_names[i], "': ", conditionMessage(e),
                 " cSEM requires every construct to appear in the ",
                 "structural model; adjust the candidate or use ",
                 "\"score_loss\"."))
    })
    cv <- do.call(pls_cvpat, c(list(refits[[1L]], refits[[2L]],
                                    .seed = cvpat_seed,
                                    .cv_folds = folds,
                                    .approach_predict = cvpat_approach),
                               dots))
    cvpat_version <- as.character(utils::packageVersion("cSEM"))
    cvpat <- data.frame(
      model_1 = model_names[1L], model_2 = model_names[2L],
      statistic = cv$test_statistic, p_value = cv$p_value,
      df = cv[["degrees of freedom"]] %||%
        cv$Information$Degrees_of_Freedom,
      testtype = cv$Testtype %||% "twosided",
      approach_predict = cvpat_approach, folds = folds,
      seed = cvpat_seed,
      favoured = if (cv$test_statistic > 0) model_names[1L]
                 else if (cv$test_statistic < 0) model_names[2L]
                 else NA_character_,
      stringsAsFactors = FALSE)
  }

  selected <- list()
  if ("bic" %in% criteria || "akaike" %in% criteria)
    selected$bic <- model_names[which.min(table$bic)]
  if ("akaike" %in% criteria)
    selected$akaike_weight <- model_names[which.max(table$akaike_weight)]
  if ("gm" %in% criteria)
    selected$gm <- model_names[which.min(table$gm)]
  if ("score_loss" %in% criteria)
    selected$score_loss <- model_names[which.min(table$cv_score_loss)]
  if (!is.null(cvpat)) selected$cvpat_csem <- cvpat$favoured

  cautions <- c(
    tx("Predictive selection among pre-declared alternatives is not theoretical confirmation: the winning candidate is the best predictor in this set, on these data, for this target.",
       "Sele\u00e7\u00e3o preditiva entre alternativas pr\u00e9-declaradas n\u00e3o \u00e9 confirma\u00e7\u00e3o te\u00f3rica: o candidato vencedor \u00e9 o melhor preditor neste conjunto, nestes dados, para este alvo."),
    tx("BIC and GM are in-sample criteria on estimated construct scores; measurement uncertainty is not propagated and k counts only the target-equation parameters (predictors plus constant).",
       "BIC e GM s\u00e3o crit\u00e9rios em amostra sobre escores estimados; a incerteza de mensura\u00e7\u00e3o n\u00e3o \u00e9 propagada e k conta apenas os par\u00e2metros da equa\u00e7\u00e3o do alvo (preditores mais constante)."))
  if ("akaike" %in% criteria)
    cautions <- c(cautions, tx(
      "Akaike weights are derived from BIC differences and are relative to this candidate set only; adding or removing a candidate changes every weight.",
      "Os pesos de Akaike derivam das diferen\u00e7as de BIC e s\u00e3o relativos apenas a este conjunto de candidatos; adicionar ou remover um candidato muda todos os pesos."))
  if ("gm" %in% criteria)
    cautions <- c(cautions, tx(
      paste0("GM uses the declared saturated reference (predictors: ",
             if (length(saturated$predictors))
               paste(saturated$predictors, collapse = ", ")
             else "none (intercept only)",
             "); a different saturated set changes GM values."),
      paste0("O GM usa a refer\u00eancia saturada declarada (preditores: ",
             if (length(saturated$predictors))
               paste(saturated$predictors, collapse = ", ")
             else "nenhum (s\u00f3 intercepto)",
             "); outro conjunto saturado muda os valores de GM.")))
  if ("score_loss" %in% criteria)
    cautions <- c(cautions, tx(
      "Score loss is native construct-score cross-validation loss with identical folds per candidate; it is not indicator-level CVPAT and not PLSpredict. Paired p-values are a paired-t approximation: repeated folds are dependent and do not create independent observations.",
      "A perda de escore \u00e9 perda de valida\u00e7\u00e3o cruzada nativa em n\u00edvel de escore do construto, com dobras id\u00eanticas por candidato; n\u00e3o \u00e9 CVPAT de indicadores nem PLSpredict. Os valores-p pareados s\u00e3o uma aproxima\u00e7\u00e3o t pareada: dobras repetidas s\u00e3o dependentes e n\u00e3o criam observa\u00e7\u00f5es independentes."))
  if (!is.null(cvpat))
    cautions <- c(cautions, tx(
      "CVPAT (cSEM) re-estimates both candidates with cSEM and tests indicator-level predictive loss over all endogenous constructs, not only the declared target; a positive statistic favours the first candidate, a negative statistic the second.",
      "O CVPAT (cSEM) reestima os dois candidatos com o cSEM e testa a perda preditiva em n\u00edvel de indicadores de todos os construtos end\u00f3genos, n\u00e3o apenas do alvo declarado; estat\u00edstica positiva favorece o primeiro candidato, negativa o segundo."))
  if (any(table$n_predictors == 0L))
    cautions <- c(cautions, tx(
      "At least one candidate has no direct predictor of the target (intercept-only equation); it is a parsimony benchmark, not a structural explanation.",
      "Ao menos um candidato n\u00e3o tem preditor direto do alvo (equa\u00e7\u00e3o s\u00f3 com intercepto); \u00e9 uma refer\u00eancia de parcim\u00f4nia, n\u00e3o uma explica\u00e7\u00e3o estrutural."))
  if (n < 100L)
    cautions <- c(cautions, tx(
      "Fewer than 100 observations: selection criteria and fold losses are unstable; treat the ranking as descriptive.",
      "Menos de 100 observa\u00e7\u00f5es: crit\u00e9rios de sele\u00e7\u00e3o e perdas por dobra s\u00e3o inst\u00e1veis; trate o ranking como descritivo."))

  structure(list(
    table = table, pairwise = pairwise, cvpat = cvpat,
    saturated = if (is.null(saturated)) NULL else
      list(predictors = saturated$predictors, r2 = saturated$r2,
           mse = saturated$mse),
    selected = selected, target = target, models = model_names,
    cautions = cautions,
    settings = list(target = target, models = model_names,
                    criteria = criteria, folds = folds, repeats = repeats,
                    seed = seed, cluster = cluster,
                    saturated_predictors = if (is.null(saturated)) NULL
                                           else saturated$predictors,
                    cvpat_approach = if ("cvpat_csem" %in% criteria)
                                       cvpat_approach else NULL,
                    cvpat_seed = cvpat_seed,
                    cvpat_engine_version = cvpat_version,
                    lang = lang, n_used = n,
                    n_units = if (is.null(score_loss)) NULL
                              else score_loss$n_units,
                    akaike_weight_basis = if ("akaike" %in% criteria)
                                            "exp(-delta_BIC/2)" else NULL)),
    class = "plssem_model_select")
}

#' Print a predictive model selection
#'
#' @param x A `plssem_model_select` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' meas <- pls_measurement(
#'   pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'   pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'   pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index")))
#' fits <- list(
#'   mediation = pls_fit(pls_model(meas, pls_structural(
#'     pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))), d,
#'     engine = "native"),
#'   full = pls_fit(pls_model(meas, pls_structural(
#'     pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"),
#'     pls_path("SOIL", "YIELD"))), d, engine = "native"))
#' print(pls_model_select(fits, target = "YIELD",
#'                        criteria = c("bic", "gm", "akaike")))
#' @export
print.plssem_model_select <- function(x, ...) {
  cat("<plsSEMflow predictive model selection>\n")
  cat("Target:", x$target, "| Models:", paste(x$models, collapse = ", "),
      "| n =", x$settings$n_used, "\n")
  print(x$table, row.names = FALSE)
  if (!is.null(x$cvpat)) {
    cat("CVPAT (cSEM, indicator level): statistic =",
        format(x$cvpat$statistic, digits = 4), ", p =",
        format(x$cvpat$p_value, digits = 4), ", favoured:",
        x$cvpat$favoured, "\n")
  }
  invisible(x)
}

# Two-stage conditional mediation -------------------------------------------
# Score regressions for the a and b equations. Other direct predecessors of
# via/to enter as covariates so the declared structural model is respected;
# the moderator main effect enters an equation when that path is moderated
# or the moderator already predicts the equation outcome.
.pls_cm_design <- function(scores, from, via, to, moderator, moderated,
                           direct, pred_via, pred_to) {
  a_terms <- from
  if (moderated %in% c("a", "both") || moderator %in% pred_via)
    a_terms <- c(a_terms, moderator)
  a_terms <- c(a_terms, setdiff(pred_via, c(from, moderator)))
  b_terms <- via
  if (direct) b_terms <- c(b_terms, from)
  if (moderated %in% c("b", "both") || moderator %in% pred_to)
    b_terms <- c(b_terms, moderator)
  b_terms <- c(b_terms, setdiff(pred_to, c(via, from, moderator)))
  build <- function(outcome, terms, interaction) {
    X <- cbind(1, as.matrix(scores[, terms, drop = FALSE]))
    colnames(X) <- c("(Intercept)", terms)
    if (!is.null(interaction)) {
      X <- cbind(X, scores[[interaction[1L]]] * scores[[interaction[2L]]])
      colnames(X)[ncol(X)] <- paste(interaction, collapse = ":")
    }
    list(X = X, y = scores[[outcome]])
  }
  list(
    a = build(via, a_terms,
              if (moderated %in% c("a", "both")) c(from, moderator)),
    b = build(to, b_terms,
              if (moderated %in% c("b", "both")) c(via, moderator)),
    a_terms = a_terms, b_terms = b_terms)
}

.pls_cm_coefs <- function(design, from, via, moderator, moderated, direct) {
  fa <- stats::lm.fit(design$a$X, design$a$y)
  fb <- stats::lm.fit(design$b$X, design$b$y)
  if (fa$rank < ncol(design$a$X) || fb$rank < ncol(design$b$X) ||
      any(!is.finite(fa$coefficients)) || any(!is.finite(fb$coefficients)))
    return(NULL)
  ca <- fa$coefficients; cb <- fb$coefficients
  get <- function(v, nm) if (nm %in% names(v)) unname(v[nm]) else 0
  c(a1 = get(ca, from),
    a3 = if (moderated %in% c("a", "both"))
           get(ca, paste(from, moderator, sep = ":")) else 0,
    b1 = get(cb, via),
    b3 = if (moderated %in% c("b", "both"))
           get(cb, paste(via, moderator, sep = ":")) else 0,
    direct = if (direct) get(cb, from) else 0,
    a_moderator = get(ca, moderator),
    b_moderator = get(cb, moderator))
}

.pls_cm_quantities <- function(co, values, moderated, direct, moderator_mean) {
  a_w <- co[["a1"]] + co[["a3"]] * values
  b_w <- co[["b1"]] + co[["b3"]] * values
  indirect <- a_w * b_w
  index <- switch(moderated,
                  a = co[["a3"]] * co[["b1"]],
                  b = co[["a1"]] * co[["b3"]],
                  both = co[["a3"]] * (co[["b1"]] + co[["b3"]] * moderator_mean) +
                    (co[["a1"]] + co[["a3"]] * moderator_mean) * co[["b3"]])
  c(indirect, if (direct) co[["direct"]] + indirect,
    index, co[["a3"]] * co[["b3"]],
    co[c("a1", "a3", "b1", "b3", "direct")])
}

#' Conditional (moderated) mediation in a declared two-stage formulation
#'
#' Estimates conditional indirect effects of `from` on `to` through `via`
#' at declared values of a `moderator` construct, and the index of
#' moderated mediation (Preacher, Rucker and Hayes, 2007). The native
#' engine does not estimate latent interactions, so the estimand is
#' two-stage: the main-effects model is estimated natively, then the a and
#' b equations are score regressions with product terms. The bootstrap
#' refits the main model in every replication (measurement re-estimated,
#' signs aligned to the reference loadings) before recomputing the score
#' regressions, so measurement uncertainty is propagated; the interaction
#' itself remains a product of construct scores, not a latent interaction.
#'
#' @param fit Converged native fit containing `from`, `via`, `to`, and
#'   `moderator`, with structural paths `from -> via` and `via -> to`
#'   (declare them with [pls_path()] or [pls_mediation()]).
#' @param from Antecedent construct name.
#' @param via Mediator construct name.
#' @param to Outcome construct name.
#' @param moderator Moderator construct name. For an observed binary
#'   moderator, declare it as a single-indicator construct first, for
#'   example `pls_reflective("IRR", "irrigation")`.
#' @param moderated Which path the moderator changes: `"b"` (`via -> to`),
#'   `"a"` (`from -> via`), or `"both"`.
#' @param moderator_values Moderator score values at which to evaluate the
#'   conditional indirect effect. Default: mean and mean plus/minus one
#'   standard deviation of the moderator score, or the two observed score
#'   values for a binary moderator. Values are in standardized construct
#'   score units.
#' @param R Bootstrap replications with refit; `0` disables intervals.
#' @param seed Optional seed; the caller's RNG state is restored.
#' @param level Confidence level for percentile intervals.
#' @param cluster Optional independent-unit column of the analysis data;
#'   whole clusters are resampled.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @return A `plssem_conditional_mediation` object: `$table` (conditional
#'   indirect effects at each moderator value, with conditional totals
#'   when a direct path exists; unrounded), `$index` (index of moderated
#'   mediation and the quadratic coefficient), `$paths` (a/b equation
#'   coefficients), `$draws` (bootstrap draws, or `NULL`), `$cautions`,
#'   and `$settings`.
#' @details The a equation regresses the mediator score on `from`, the
#'   moderator (when the a path is moderated or the moderator already
#'   predicts `via`), the `from:moderator` product when applicable, and
#'   the other direct predecessors of `via` as covariates. The b equation
#'   regresses the outcome score on `via`, `from` when a direct path is
#'   declared, the moderator (when the b path is moderated or the
#'   moderator already predicts `to`), the `via:moderator` product when
#'   applicable, and the other direct predecessors of `to`. With
#'   `a(W) = a1 + a3 * W` and `b(W) = b1 + b3 * W`, the conditional
#'   indirect effect is `a(W) * b(W)`. The index of moderated mediation is
#'   `a3 * b1` when only the a path is moderated, `a1 * b3` when only the
#'   b path is moderated, and the derivative of the conditional indirect
#'   effect at the moderator mean when both paths are moderated (then the
#'   indirect effect is quadratic in `W`, with coefficient `a3 * b3`).
#'   Intervals are marginal percentile intervals, suppressed with a
#'   declared caution below 20 valid draws or 90 percent valid
#'   replications. Causal mediation additionally requires no unmeasured
#'   confounding of the antecedent-mediator, mediator-outcome, and
#'   antecedent-outcome relations and no post-treatment confounder of the
#'   mediator-outcome relation; none of that is tested here.
#' @references
#' Preacher, K. J., Rucker, D. D., & Hayes, A. F. (2007). Addressing
#' moderated mediation hypotheses: Theory, methods, and prescriptions.
#' Multivariate Behavioral Research, 42(1), 185-227.
#' doi:10.1080/00273170701341316
#'
#' Muller, D., Judd, C. M., & Yzerbyt, V. Y. (2005). When moderation is
#' mediated and mediation is moderated. Journal of Personality and Social
#' Psychology, 89(6), 852-863.
#' @examples
#' # 1. Agronomic: soil -> leaf nutrition -> yield, moderated by canopy.
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("CANOPY", c("ndvi", "lai", "chlorophyll")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass",
#'                               "harvest_index"))),
#'   pls_structural(pls_mediation("SOIL", "NUTR", "YIELD"),
#'                  pls_path("CANOPY", "NUTR"), pls_path("CANOPY", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' cm <- pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD", "CANOPY",
#'                                 moderated = "b", R = 99L, seed = 1L)
#' cm$table
#' cm$index
#'
#' # 2. Known truth: indirect effect grows with the moderator.
#' set.seed(11)
#' n <- 300
#' x <- rnorm(n); w <- rnorm(n)
#' med <- 0.5 * x + 0.2 * w + rnorm(n, sd = 0.8)
#' sim <- data.frame(x = x, w = w, med = med,
#'                   y = 0.2 * x + 0.3 * med + 0.25 * med * w + 0.1 * w +
#'                     rnorm(n, sd = 0.8))
#' ms <- pls_model(
#'   pls_measurement(pls_reflective("X", "x"), pls_reflective("W", "w"),
#'                   pls_reflective("MED", "med"),
#'                   pls_reflective("Y", "y")),
#'   pls_structural(pls_mediation("X", "MED", "Y"),
#'                  pls_path("W", "MED"), pls_path("W", "Y")))
#' cm_sim <- pls_conditional_mediation(pls_fit(ms, sim, engine = "native"),
#'                                     "X", "MED", "Y", "W",
#'                                     moderator_values = c(-1, 0, 1),
#'                                     R = 99L, seed = 1L)
#' cm_sim$table  # conditional indirect effect increases with W
#' cm_sim$index
#'
#' # 3. Integration: unconditional effects and moderation test beside it.
#' pls_effects(fit)
#' pls_moderation_test(fit, "NUTR", "CANOPY", "YIELD", R = 49L, seed = 1L)
#' cm_pt <- pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD",
#'                                    "CANOPY", moderated = "both",
#'                                    R = 49L, seed = 1L, lang = "pt")
#' cm_pt$table
#' cm_pt$cautions
#' @export
pls_conditional_mediation <- function(fit, from, via, to, moderator,
                                      moderated = c("b", "a", "both"),
                                      moderator_values = NULL,
                                      R = 1999L, seed = NULL, level = 0.95,
                                      cluster = NULL,
                                      lang = c("en", "pt")) {
  lang <- match.arg(lang)
  moderated <- match.arg(moderated)
  tx <- function(en, pt) if (lang == "pt") pt else en
  .pls_check_fit(fit)
  if (!identical(fit$engine, "native") || !isTRUE(fit$native$converged))
    .pls_abort("pls_conditional_mediation() requires a converged native ",
               "fit (engine = \"native\"); the two-stage estimand is built ",
               "on native construct scores and refits.")
  cn <- .pls_construct_names(fit$model)
  roles <- c(from = from, via = via, to = to, moderator = moderator)
  for (nm in names(roles)) {
    if (!.pls_names_valid(roles[[nm]], scalar = TRUE) ||
        !roles[[nm]] %in% cn)
      .pls_abort(nm, " must name one construct of the fitted model. ",
                 "Available: ", paste(cn, collapse = ", "),
                 ". For an observed moderator, declare it first as a ",
                 "single-indicator construct, for example ",
                 "pls_reflective(\"IRR\", \"irrigation\").")
  }
  if (anyDuplicated(unname(roles)))
    .pls_abort("from, via, to, and moderator must be four distinct ",
               "constructs.")
  R <- .pls_ms_int(R, "R", 0L)
  .pls_ms_seed(seed)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    .pls_abort("level must be between zero and one.")

  paths <- .pls_paths_df(fit$model)
  has_path <- function(a, b) any(paths$from == a & paths$to == b)
  if (!has_path(from, via) || !has_path(via, to))
    .pls_abort("Conditional mediation needs structural paths ", from,
               " -> ", via, " and ", via, " -> ", to,
               " in the fitted model; declare them with pls_path() or ",
               "pls_mediation(\"", from, "\", \"", via, "\", \"", to,
               "\") and refit. Declared paths: ",
               paste(paths$from, "->", paths$to, collapse = ", "), ".")
  direct <- has_path(from, to)
  mediation_declared <- any(vapply(
    fit$model$structural$relations,
    function(r) identical(r$type, "mediation") && identical(r$from, from) &&
      identical(r$via, via) && identical(r$to, to), logical(1)))
  pred_via <- unique(paths$from[paths$to == via])
  pred_to <- unique(paths$from[paths$to == to])

  scores <- fit$native$scores
  n <- nrow(scores)
  w <- scores[[moderator]]
  if (!is.numeric(w) || any(!is.finite(w)) || stats::sd(w) <= 0)
    .pls_abort("Moderator construct '", moderator, "' has constant or ",
               "non-finite scores; conditional effects are undefined.")
  w_mean <- mean(w); w_sd <- stats::sd(w)
  binary_moderator <- length(unique(w)) == 2L
  if (is.null(moderator_values)) {
    if (binary_moderator) {
      moderator_values <- sort(unique(w))
      value_labels <- c("low (observed)", "high (observed)")
    } else {
      moderator_values <- w_mean + c(-1, 0, 1) * w_sd
      value_labels <- c("mean - 1 SD", "mean", "mean + 1 SD")
    }
  } else {
    if (!is.numeric(moderator_values) || !length(moderator_values) ||
        any(!is.finite(moderator_values)) ||
        anyDuplicated(moderator_values))
      .pls_abort("moderator_values must be distinct finite numbers in ",
                 "standardized moderator score units.")
    moderator_values <- sort(moderator_values)
    value_labels <- rep("declared", length(moderator_values))
  }

  design <- .pls_cm_design(scores, from, via, to, moderator, moderated,
                           direct, pred_via, pred_to)
  co <- .pls_cm_coefs(design, from, via, moderator, moderated, direct)
  if (is.null(co))
    .pls_abort("The two-stage score regressions are rank deficient; ",
               "check collinearity among ", from, ", ", via, ", ",
               moderator, ", and the structural predecessors.")
  quantities <- .pls_cm_quantities(co, moderator_values, moderated, direct,
                                   w_mean)
  q_names <- c(paste0("indirect_", seq_along(moderator_values)),
               if (direct) paste0("total_", seq_along(moderator_values)),
               "index", "quadratic", "a1", "a3", "b1", "b3", "direct")
  names(quantities) <- q_names

  draws <- NULL; n_valid <- 0L
  if (R > 0L) {
    data <- fit$native$data_used
    if (is.null(cluster)) {
      units <- as.list(seq_len(n)); unit_id <- seq_len(n)
    } else {
      if (!is.character(cluster) || length(cluster) != 1L ||
          is.na(cluster) || !cluster %in% names(data))
        .pls_abort("cluster must name one column of the analysis data. ",
                   "Available: ", paste(names(data), collapse = ", "), ".")
      g <- data[[cluster]]
      if (!is.atomic(g) || !is.null(dim(g)) || anyNA(g) ||
          any(!nzchar(as.character(g))))
        .pls_abort("cluster column '", cluster, "' has invalid identifiers.")
      unit_id <- match(as.character(g), unique(as.character(g)))
      units <- split(seq_len(n), unit_id)
    }
    st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
    if (!is.null(seed)) set.seed(seed)
    draws <- matrix(NA_real_, R, length(quantities),
                    dimnames = list(NULL, q_names))
    for (r in seq_len(R)) {
      idx <- unlist(units[sample.int(length(units), length(units),
                                     replace = TRUE)], use.names = FALSE)
      draws[r, ] <- tryCatch({
        ftr <- do.call(.pls_native_fit,
                       c(list(model = fit$model,
                              data = data[idx, , drop = FALSE]),
                         fit$native$settings))
        if (!isTRUE(ftr$converged)) stop("refit did not converge")
        signs <- .pls_boot_signs(ftr, fit$native)
        sc <- ftr$scores
        for (nm in names(signs)) sc[[nm]] <- sc[[nm]] * signs[[nm]]
        dtr <- .pls_cm_design(sc, from, via, to, moderator, moderated,
                              direct, pred_via, pred_to)
        ctr <- .pls_cm_coefs(dtr, from, via, moderator, moderated, direct)
        if (is.null(ctr)) stop("rank deficient replication")
        .pls_cm_quantities(ctr, moderator_values, moderated, direct, w_mean)
      }, error = function(e) rep(NA_real_, length(quantities)))
    }
    n_valid <- sum(stats::complete.cases(draws))
  }
  valid_fraction <- if (R > 0L) n_valid / R else NA_real_
  intervals_ok <- R > 0L && n_valid >= 20L && valid_fraction >= 0.90
  alpha <- (1 - level) / 2
  summarize <- function(nm) {
    est <- unname(quantities[nm])
    if (R > 0L && n_valid >= 2L) {
      d <- draws[stats::complete.cases(draws), nm]
      se <- stats::sd(d)
      ci <- if (intervals_ok) .pls_quantile(d, c(alpha, 1 - alpha))
            else c(NA_real_, NA_real_)
    } else {
      se <- NA_real_; ci <- c(NA_real_, NA_real_)
    }
    c(estimate = est, boot_se = se, conf_low = ci[1L], conf_high = ci[2L])
  }

  table <- do.call(rbind, lapply(seq_along(moderator_values), function(j) {
    ind <- summarize(paste0("indirect_", j))
    data.frame(moderator_value = moderator_values[j],
               value_label = value_labels[j],
               a_path = co[["a1"]] + co[["a3"]] * moderator_values[j],
               b_path = co[["b1"]] + co[["b3"]] * moderator_values[j],
               indirect = ind[["estimate"]], boot_se = ind[["boot_se"]],
               conf_low = ind[["conf_low"]],
               conf_high = ind[["conf_high"]],
               direct = if (direct) co[["direct"]] else NA_real_,
               total = if (direct)
                 summarize(paste0("total_", j))[["estimate"]] else NA_real_,
               stringsAsFactors = FALSE)
  }))
  rownames(table) <- NULL
  index_def <- switch(moderated,
                      a = "a3 * b1",
                      b = "a1 * b3",
                      both = "derivative at moderator mean")
  idx_sum <- summarize("index"); quad_sum <- summarize("quadratic")
  index <- data.frame(
    term = c("index_of_moderated_mediation", "quadratic_coefficient"),
    definition = c(index_def, "a3 * b3"),
    estimate = c(idx_sum[["estimate"]],
                 if (moderated == "both") quad_sum[["estimate"]] else NA_real_),
    boot_se = c(idx_sum[["boot_se"]],
                if (moderated == "both") quad_sum[["boot_se"]] else NA_real_),
    conf_low = c(idx_sum[["conf_low"]],
                 if (moderated == "both") quad_sum[["conf_low"]] else NA_real_),
    conf_high = c(idx_sum[["conf_high"]],
                  if (moderated == "both") quad_sum[["conf_high"]] else NA_real_),
    stringsAsFactors = FALSE)
  path_rows <- list(
    c("a1", paste(from, "->", via)),
    c("a3", paste0(from, ":", moderator, " -> ", via)),
    c("b1", paste(via, "->", to)),
    c("b3", paste0(via, ":", moderator, " -> ", to)),
    c("direct", paste(from, "->", to, "(direct)")))
  applicable <- c(a1 = TRUE, a3 = moderated %in% c("a", "both"), b1 = TRUE,
                  b3 = moderated %in% c("b", "both"), direct = direct)
  paths_table <- do.call(rbind, lapply(path_rows, function(pr) {
    s <- summarize(pr[1L])
    if (!applicable[[pr[1L]]])
      s[] <- NA_real_
    data.frame(term = pr[1L], path = pr[2L], estimate = s[["estimate"]],
               boot_se = s[["boot_se"]], conf_low = s[["conf_low"]],
               conf_high = s[["conf_high"]], stringsAsFactors = FALSE)
  }))
  rownames(paths_table) <- NULL

  cautions <- c(
    tx("Two-stage estimand: the native engine refuses latent interactions, so moderation enters as a product of construct scores in score regressions. The bootstrap refits the main model (measurement re-estimated, signs aligned), but this is not latent-interaction estimation.",
       "Estimando two-stage: o motor nativo recusa intera\u00e7\u00f5es latentes, ent\u00e3o a modera\u00e7\u00e3o entra como produto de escores de construtos em regress\u00f5es de escores. O bootstrap reestima o modelo principal (mensura\u00e7\u00e3o reestimada, sinais alinhados), mas isso n\u00e3o \u00e9 estima\u00e7\u00e3o de intera\u00e7\u00e3o latente."),
    tx("Causal mediation requires no unmeasured confounding of the antecedent-mediator, mediator-outcome, and antecedent-outcome relations and no post-treatment mediator-outcome confounder; none of that is tested here.",
       "Media\u00e7\u00e3o causal exige aus\u00eancia de confundimento n\u00e3o medido nas rela\u00e7\u00f5es antecedente-mediador, mediador-desfecho e antecedente-desfecho e nenhum confundidor p\u00f3s-tratamento do mediador-desfecho; nada disso \u00e9 testado aqui."),
    tx("Moderator values are in standardized construct-score units, fixed at their original-sample values in the bootstrap; intervals are marginal percentile intervals, not simultaneous.",
       "Os valores do moderador est\u00e3o em unidades de escore padronizado do construto, fixos nos valores da amostra original no bootstrap; os intervalos s\u00e3o percentis marginais, n\u00e3o simult\u00e2neos."))
  if (!mediation_declared)
    cautions <- c(cautions, tx(
      "No pls_mediation() relation for this from/via/to was declared in the model; the indirect effect is built from the two structural paths only.",
      "Nenhuma rela\u00e7\u00e3o pls_mediation() para este from/via/to foi declarada no modelo; o efeito indireto \u00e9 constru\u00eddo apenas dos dois caminhos estruturais."))
  if (!direct)
    cautions <- c(cautions, tx(
      "No direct path from antecedent to outcome is declared; the direct effect is constrained to zero and totals equal the conditional indirect effects.",
      "Nenhum caminho direto do antecedente ao desfecho foi declarado; o efeito direto \u00e9 restringido a zero e os totais igualam os efeitos indiretos condicionais."))
  if (moderated == "both")
    cautions <- c(cautions, tx(
      "With both paths moderated the conditional indirect effect is quadratic in the moderator; the reported index is its derivative at the moderator mean, not a single constant index.",
      "Com ambos os caminhos moderados, o efeito indireto condicional \u00e9 quadr\u00e1tico no moderador; o \u00edndice relatado \u00e9 sua derivada na m\u00e9dia do moderador, n\u00e3o um \u00edndice constante \u00fanico."))
  if (binary_moderator)
    cautions <- c(cautions, tx(
      "The moderator score takes two observed values (binary moderator); conditional effects are evaluated at those standardized score values, not at raw 0/1.",
      "O escore do moderador assume dois valores observados (moderador bin\u00e1rio); os efeitos condicionais s\u00e3o avaliados nesses valores de escore padronizado, n\u00e3o em 0/1 bruto."))
  if (any(moderator_values < min(w) | moderator_values > max(w)))
    cautions <- c(cautions, tx(
      "At least one moderator value lies outside the observed moderator score range; that conditional effect is an extrapolation.",
      "Ao menos um valor do moderador est\u00e1 fora da amplitude observada do escore do moderador; esse efeito condicional \u00e9 uma extrapola\u00e7\u00e3o."))
  if (R == 0L)
    cautions <- c(cautions, tx(
      "Bootstrap disabled (R = 0): point estimates only, no intervals.",
      "Bootstrap desativado (R = 0): apenas estimativas pontuais, sem intervalos."))
  else if (!intervals_ok)
    cautions <- c(cautions, tx(
      paste0("Intervals suppressed: ", n_valid, " of ", R,
             " bootstrap replications were valid (house guards: at least ",
             "20 valid draws and 90 percent validity)."),
      paste0("Intervalos suprimidos: ", n_valid, " de ", R,
             " r\u00e9plicas bootstrap foram v\u00e1lidas (guardas da casa: ",
             "ao menos 20 r\u00e9plicas v\u00e1lidas e 90 por cento de ",
             "validade).")))
  else if (R < 999L)
    cautions <- c(cautions, tx(
      "Few bootstrap replications; assess interval stability before reporting.",
      "Poucas r\u00e9plicas bootstrap; avalie a estabilidade dos intervalos antes de relatar."))
  if (n < 100L)
    cautions <- c(cautions, tx(
      "Fewer than 100 observations: conditional indirect effects and their intervals are unstable.",
      "Menos de 100 observa\u00e7\u00f5es: efeitos indiretos condicionais e seus intervalos s\u00e3o inst\u00e1veis."))

  structure(list(
    table = table, index = index, paths = paths_table,
    draws = draws, from = from, via = via, to = to, moderator = moderator,
    moderated = moderated, cautions = cautions,
    settings = list(from = from, via = via, to = to, moderator = moderator,
                    moderated = moderated,
                    moderator_values = moderator_values,
                    value_labels = value_labels,
                    moderator_mean = w_mean, moderator_sd = w_sd,
                    binary_moderator = binary_moderator,
                    direct_path = direct,
                    mediation_declared = mediation_declared,
                    a_terms = design$a_terms, b_terms = design$b_terms,
                    R = R, seed = seed, level = level, cluster = cluster,
                    lang = lang, n_used = n, n_valid = n_valid,
                    valid_fraction = valid_fraction,
                    estimand = "two-stage score regressions, bootstrap with refit")),
    class = "plssem_conditional_mediation")
}

#' Print a conditional mediation analysis
#'
#' @param x A `plssem_conditional_mediation` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("CANOPY", c("ndvi", "lai", "chlorophyll")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass",
#'                               "harvest_index"))),
#'   pls_structural(pls_mediation("SOIL", "NUTR", "YIELD"),
#'                  pls_path("CANOPY", "NUTR"), pls_path("CANOPY", "YIELD")))
#' print(pls_conditional_mediation(pls_fit(m, d, engine = "native"),
#'                                 "SOIL", "NUTR", "YIELD", "CANOPY",
#'                                 R = 49L, seed = 1L))
#' @export
print.plssem_conditional_mediation <- function(x, ...) {
  cat("<plsSEMflow conditional mediation (two-stage)>\n")
  cat(x$from, "->", x$via, "->", x$to, "| moderator:", x$moderator,
      "| moderated path:", x$moderated, "| n =", x$settings$n_used, "\n")
  print(x$table, row.names = FALSE)
  print(x$index, row.names = FALSE)
  invisible(x)
}
