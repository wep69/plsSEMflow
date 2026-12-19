#' Delete-one-unit sensitivity for native PLS path models
#'
#' Refit the complete model after omitting each selected independent unit.
#' Align construct orientation to the full fit before comparing parameters.
#' @param fit Converged native plssem_fit object.
#' @param unit Omit one case or one complete cluster at a time.
#' @param cluster Name of a cluster identifier column in the analysis data.
#'   Required for cluster deletion. No missing identifiers are allowed.
#' @param parameters Parameter families to compare: path, loading, weight.
#' @param sign_tol Nonnegative absolute tolerance for classifying signs near zero.
#' @return List of per-unit diagnostics, parameter changes, summary and settings.
#' @details Diagnostic only. All refits use the original native settings and
#'   complete-case analysis sample; preprocessing and measurement weights are
#'   recomputed. No automatic exclusion, bias correction, jackknife standard
#'   error, p-values or confidence intervals. The user must identify the
#'   independent unit. Deleting unequal clusters can change sample composition.
#'   The maximum observed change is conditional on successful refits; failures
#'   are retained. A sign reversal is counted only when both estimates exceed
#'   sign_tol in magnitude. It is not evidence of statistical significance.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' # A subset keeps this delete-one example fast:
#' fit <- pls_fit(m, d[seq_len(120), ], engine = "native")
#' jack <- pls_jackknife(fit)
#' head(jack$summary)
#' @export
pls_jackknife <- function(fit, unit = c("case", "cluster"), cluster = NULL,
                          parameters = c("path", "loading", "weight"),
                          sign_tol = sqrt(.Machine$double.eps)) {
  .pls_check_fit(fit)
  unit <- match.arg(unit)
  if (!identical(fit$engine, "native") || !isTRUE(fit$native$converged))
    .pls_abort("Jackknife sensitivity requires a converged native fit.")
  if (!is.character(parameters) || !length(parameters) || anyNA(parameters) ||
      anyDuplicated(parameters) || !all(parameters %in% c("path", "loading", "weight")))
    .pls_abort("Select unique parameter families: path, loading, weight.")
  if (!is.numeric(sign_tol) || length(sign_tol) != 1L || !is.finite(sign_tol) || sign_tol < 0)
    .pls_abort("sign_tol must be a finite nonnegative scalar.")
  d <- fit$native$data_used
  n <- nrow(d)
  original_rows <- fit$native$preprocessing$rows_used
  if (length(original_rows) != n) .pls_abort("Analysis row provenance is missing; refit with the current package.")
  if (unit == "cluster") {
    if (!is.character(cluster) || length(cluster) != 1L || is.na(cluster) || !cluster %in% names(d))
      .pls_abort("cluster must be the name of a column in the analysis data.")
    g <- d[[cluster]]
    if (!is.atomic(g) || !is.null(dim(g)) || anyNA(g) || any(!nzchar(as.character(g))))
      .pls_abort("Cluster identifiers must be nonmissing, nonempty scalar labels.")
    labels <- unique(as.character(g))
    groups <- lapply(labels, function(x) which(as.character(g) == x))
  } else {
    if (!is.null(cluster)) .pls_abort("cluster is only used with unit = 'cluster'.")
    labels <- as.character(original_rows)
    groups <- as.list(seq_len(n))
  }
  G <- length(groups)
  if (G < 3L) .pls_abort("At least three deletion units are required for this diagnostic.")
  if (G < 10L) .pls_warn("Few deletion units: sensitivity is descriptive and cannot certify inference.")
  ref <- .pls_boot_extract(fit$native)
  if (anyDuplicated(names(ref)) || any(!is.finite(ref))) .pls_abort("Reference parameters must be unique and finite.")
  ref <- ref[sub("::.*$", "", names(ref)) %in% parameters]
  if (!length(ref)) .pls_abort("No parameters in the selected families.")
  changes <- vector("list", G); records <- vector("list", G)
  for (i in seq_len(G)) {
    omit <- groups[[i]]; keep <- setdiff(seq_len(n), omit)
    warnings <- character(); err <- ""
    val <- tryCatch(withCallingHandlers({
      ans <- .pls_boot_stat_native(fit, keep)
      if (anyDuplicated(names(ans)) || !all(names(ref) %in% names(ans)))
        .pls_abort("Refit parameter identifiers differ from reference.")
      ans <- ans[names(ref)]
      if (any(!is.finite(ans))) .pls_abort("Refit parameters are not finite.")
      ans
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) {err <<- conditionMessage(e); NULL})
    ok <- !is.null(val)
    if (!ok) val <- stats::setNames(rep(NA_real_, length(ref)), names(ref))
    delta <- unname(val - ref)
    flip <- ifelse(abs(ref) > sign_tol & abs(val) > sign_tol,
                   sign(ref) != sign(val), FALSE)
    flip[!is.finite(val)] <- NA
    changes[[i]] <- data.frame(unit_id = i, unit_label = labels[i],
      parameter = names(ref), family = sub("::.*$", "", names(ref)),
      full_estimate = unname(ref), omitted_estimate = unname(val),
      change = delta, abs_change = abs(delta), sign_reversal = unname(flip),
      stringsAsFactors = FALSE)
    records[[i]] <- data.frame(unit_id = i, unit_label = labels[i],
      n_removed = length(omit), n_retained = length(keep), success = ok,
      error = err, warning = paste(warnings, collapse = " | "), stringsAsFactors = FALSE)
    records[[i]]$original_rows_removed <- I(list(original_rows[omit]))
  }
  units <- do.call(rbind, records); details <- do.call(rbind, changes)
  rownames(units) <- rownames(details) <- NULL
  summary <- do.call(rbind, lapply(names(ref), function(key) {
    z <- details[details$parameter == key, , drop = FALSE]
    good <- which(is.finite(z$change)); k <- length(good)
    idx <- if (k) good[which.max(z$abs_change[good])] else NA_integer_
    data.frame(parameter = key, full_estimate = unname(ref[key]),
      units_attempted = G, units_valid = k, valid_fraction = k/G,
      min_estimate = if (k) min(z$omitted_estimate[good]) else NA_real_,
      max_estimate = if (k) max(z$omitted_estimate[good]) else NA_real_,
      max_abs_change = if (k) z$abs_change[idx] else NA_real_,
      most_influential_unit = if (k) z$unit_label[idx] else NA_character_,
      sign_reversals = if (k) sum(z$sign_reversal[good]) else NA_integer_,
      stringsAsFactors = FALSE)
  }))
  rownames(summary) <- NULL
  if (any(!units$success)) .pls_warn("Some deletion refits failed; inspect unit diagnostics before interpreting sensitivity.")
  list(summary = summary, changes = details, units = units,
       settings = list(engine = "native", unit = unit, cluster = cluster,
                       n_rows = n, n_units = G, sign_tol = sign_tol,
                       fit_settings = fit$native$settings,
                       interpretation = "Descriptive deletion sensitivity; no inferential calibration."))
}
