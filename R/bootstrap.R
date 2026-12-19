# Bootstrap inference ------------------------------------------------------

.pls_boot_stat_native <- function(fit, idx) {
  f <- do.call(.pls_native_fit, c(list(model=fit$model, data=fit$native$data_used[idx, , drop=FALSE]), fit$native$settings))
  if (!isTRUE(f$converged)) .pls_abort("Bootstrap refit did not converge.")
  .pls_boot_extract(f, fit$native)
}

.pls_boot_signs <- function(f, reference) {
  # Align all construct signs to the reference loading vector, not a changing dominant indicator.
  signs <- stats::setNames(rep(1, ncol(reference$scores)), names(reference$scores))
  for (cn in names(signs)) {
    a <- reference$loadings[reference$loadings$construct == cn, ]
    b <- f$loadings[f$loadings$construct == cn, ]
    aligned <- b$loading[match(a$indicator, b$indicator)]
    den <- sqrt(sum(a$loading^2)) * sqrt(sum(aligned^2))
    cosine <- sum(a$loading * aligned) / den
    if (!is.finite(cosine) || abs(cosine) <= sqrt(.Machine$double.eps)) .pls_abort("Undefined bootstrap sign alignment.")
    signs[cn] <- sign(cosine)
  }
  signs
}

.pls_boot_extract <- function(f, reference = f, signs = NULL) {
  if (is.null(signs)) signs <- .pls_boot_signs(f, reference)
  f$paths$estimate <- f$paths$estimate * signs[f$paths$from] * signs[f$paths$to]
  f$loadings$loading <- f$loadings$loading * signs[f$loadings$construct]
  f$weights$weight <- f$weights$weight * signs[f$weights$construct]
  p <- f$paths; l <- f$loadings; w <- f$weights
  c(.pls_boot_named("path", paste(p$from, p$to, sep=" -> "), p$estimate),
    .pls_boot_named("loading", paste(l$construct, l$indicator, sep=" =~ "), l$loading),
    .pls_boot_named("weight", paste(w$construct, w$indicator, sep=" <~ "), w$weight))
}

.pls_bca_limits <- function(theta0, boot, jack, level) {
  alpha <- (1 - level) / 2
  boot <- boot[is.finite(boot)]
  if (!is.finite(theta0) || length(boot) < 2L || length(jack) < 3L || any(!is.finite(jack))) return(c(NA_real_, NA_real_))
  prop <- mean(boot < theta0)
  if (prop <= 0 || prop >= 1) return(c(NA_real_, NA_real_))
  z0 <- stats::qnorm(prop)
  jbar <- mean(jack, na.rm = TRUE)
  num <- sum((jbar - jack)^3, na.rm = TRUE)
  den <- 6 * (sum((jbar - jack)^2, na.rm = TRUE)^(3/2))
  if (!is.finite(den) || den <= 0) return(c(NA_real_, NA_real_))
  a <- num / den
  z <- stats::qnorm(c(alpha, 1 - alpha))
  divisor <- 1 - a * (z0 + z)
  if (any(!is.finite(divisor) | divisor <= 0)) return(c(NA_real_, NA_real_))
  adj <- stats::pnorm(z0 + (z0 + z) / divisor)
  .pls_quantile(boot, adj)
}

#' Bootstrap a fitted PLS-SEM model
#'
#' Resamples cases or clusters from a fitted native model and computes percentile, basic, or BCa intervals for paths, loadings, and weights (optionally extended diagnostics).
#'
#' @param fit Fitted model.
#' @param R Number of bootstrap replications. This is deliberately user-controlled.
#' @param seed Optional seed.
#' @param level Confidence level.
#' @param interval `percentile`, `basic`, or `bca`.
#' @param unit Resampling unit. `cluster` performs cluster bootstrap.
#' @param cluster For `unit = "cluster"`, the **name** of a column in the fitted
#'   data holding the group labels, given as a single string, for example
#'   `cluster = "farm_id"`. A vector of labels is rejected, because the
#'   resampling groups are read from the column. Report the number of clusters
#'   next to the interval: a cluster bootstrap over very few groups can give a
#'   **narrower** interval than the case bootstrap rather than a wider one.
#' @param parallel Logical; native parallelization is currently not automatic.
#' @param extended Logical; include alpha, rhoC, AVE, HTMT, HTMT2, endogenous
#'   R2, adjusted R2, fixed-score f2, specific and aggregate indirect and total
#'   effects in the same native resampling run. Default FALSE preserves the
#'   original parameter families.
#' @param min_valid Minimum finite draws for an interval; NULL uses 20 for
#'   extended runs or 2 for legacy runs.
#' @param min_valid_fraction Minimum fraction of finite draws; NULL uses .90
#'   for extended runs or zero for legacy runs.
#' @param max_paths Maximum number of directed routes for extended runs.
#' @return A `plssem_bootstrap` object containing draws, confidence intervals,
#'   per-replicate and jackknife diagnostics, and resampling metadata.
#' @details Extended intervals are marginal and conditional on finite refits;
#'   HTMT and HTMT2 here are also conditional on successful model refits. For
#'   correlation-only resampling see pls_measurement_interpret(). Undefined
#'   statistics are not replaced. BCa deletes one resampling unit at a time;
#'   cluster BCa is experimental and needs coverage validation, especially for
#'   unequal or few clusters. Basic intervals can extend beyond natural bounds.
#'   No truncation, automatic deletion, or guarantee of small-sample coverage.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' boot <- pls_bootstrap(fit, R = 99L, seed = 1L)
#' boot$table[boot$table$component == "path", ]
#' @export
pls_bootstrap <- function(fit, R = 999L, seed = NULL, level = 0.95,
                          interval = c("percentile", "basic", "bca"),
                          unit = c("case", "cluster"), cluster = NULL, parallel = FALSE,
                          extended = FALSE, min_valid = NULL, min_valid_fraction = NULL,
                          max_paths = 10000L) {
  .pls_check_fit(fit); interval <- match.arg(interval); unit <- match.arg(unit)
  if (!is.logical(extended) || length(extended)!=1L || is.na(extended)) .pls_abort("extended must be TRUE or FALSE.")
  if (fit$engine != "native" && (extended || !is.null(min_valid) || !is.null(min_valid_fraction)))
    .pls_abort("Extended bootstrap and validity guards currently require the native engine.")
  if (is.null(min_valid)) min_valid <- if (extended) 20L else 2L
  if (is.null(min_valid_fraction)) min_valid_fraction <- if (extended) .90 else 0
  if (!is.numeric(min_valid) || length(min_valid)!=1L || !is.finite(min_valid) || min_valid<2 || min_valid!=floor(min_valid)) .pls_abort("min_valid must be an integer of at least 2.")
  if (!is.numeric(min_valid_fraction) || length(min_valid_fraction)!=1L || !is.finite(min_valid_fraction) || min_valid_fraction<0 || min_valid_fraction>1) .pls_abort("min_valid_fraction must be between zero and one.")
  if (!is.numeric(max_paths) || length(max_paths)!=1L || !is.finite(max_paths) || max_paths<1 || max_paths!=floor(max_paths)) .pls_abort("max_paths must be a positive integer.")
  if (length(R) != 1L || !is.finite(R) || R != floor(R) || R < 2 || R > .Machine$integer.max) .pls_abort("R must be an integer of at least 2.")
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) .pls_abort("level must be between zero and one.")
  if (isTRUE(parallel)) .pls_warn("Native parallel bootstrap is not implemented; using sequential execution.")
  R <- as.integer(R); if (R < 20L) .pls_warn("Very small R: confidence intervals may be unstable. This may be acceptable only for code demonstrations.")
  .pls_st <- .pls_rng_save(); on.exit(.pls_rng_restore(.pls_st), add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  if (fit$engine == "cSEM") {
    if (unit != "case") .pls_abort("Cluster bootstrap is not implemented by this cSEM wrapper.")
    res <- cSEM::resamplecSEMResults(fit$backend, .resample_method = "bootstrap", .R = R, .seed = seed)
    return(structure(list(engine = "cSEM", backend = res, R = R, seed = seed,
                          level = level, interval = interval, unit = "case",
                          reference = .pls_csem_reference(fit)), class = "plssem_bootstrap"))
  }
  if (fit$engine == "plssem") {
    .pls_abort("For plssem-backed fits, use pls_ordinal(), pls_multilevel(), or plssem::pls() directly for backend bootstrap. Unified intervals are not implemented.")
  }
  if (fit$engine != "native") .pls_abort("Unified bootstrap is currently implemented for native and cSEM engines.")
  if (!isTRUE(fit$native$converged)) .pls_abort("Cannot bootstrap a non-converged native fit.")
  data <- fit$native$data_used
  n <- nrow(data)
  theta0 <- .pls_boot_extract(fit$native)
  if (any(!is.finite(theta0))) .pls_abort("Nonfinite primary reference estimates.")
  primary_keys <- names(theta0)
  routes <- if (extended) .pls_effect_routes(fit$native$paths, max_paths) else NULL
  if (extended) theta0 <- c(theta0, .pls_boot_extended(fit, fit$native, theta0, routes))
  if (anyDuplicated(names(theta0))) .pls_abort("Ambiguous bootstrap statistic identifiers.")
  draws <- matrix(NA_real_, nrow = R, ncol = length(theta0), dimnames = list(NULL, names(theta0)))
  if (unit == "cluster") {
    # Validate the *type* before using it. `%in%` with a vector on the left
    # returns a vector, and `!vector` inside `if` fails with the internal
    # "coercion to logical(1)" message, which says nothing about clusters.
    if (is.null(cluster)) {
      .pls_abort(paste(
        "Cluster bootstrap needs the NAME of a column in the data, for example",
        "cluster = 'farm_id'. It does not take the vector of group labels."))
    }
    if (!is.character(cluster) || length(cluster) != 1L) {
      .pls_abort(paste(
        "cluster must be a single column name given as a character string,",
        "for example cluster = 'farm_id'. A vector of group labels was given;",
        "the resampling groups are read from the column inside the data."))
    }
    if (!cluster %in% names(data)) {
      .pls_abort(paste0("Column '", cluster, "' is not in the data. Available: ",
                        paste(names(data), collapse = ", "), "."))
    }
    if (anyNA(data[[cluster]])) .pls_abort("Missing cluster identifiers are not allowed in the analysis sample.")
    if (!is.atomic(data[[cluster]]) || !is.null(dim(data[[cluster]])) || any(!nzchar(as.character(data[[cluster]]))))
      .pls_abort("Cluster identifiers must be nonempty scalar labels.")
    cl <- unique(data[[cluster]])
    if (length(cl) < 2L) {
      .pls_abort("Cluster bootstrap needs at least two distinct groups in the column.")
    }
  }
  if (unit == "case" && !is.null(cluster)) .pls_abort("cluster requires unit = 'cluster'.")
  n_units <- if (unit == "cluster") length(cl) else n
  if (n_units < 10L) .pls_warn("Few independent resampling units: intervals may be unstable; increasing R does not increase sample size.")
  if (interval == "bca" && unit == "cluster") .pls_warn("Cluster BCa is experimental, particularly with unequal cluster sizes.")
  records <- vector("list", R)
  for (b in seq_len(R)) {
    if (unit == "case") {
      idx <- sample.int(n, n, replace = TRUE)
    } else {
      chosen <- cl[sample.int(length(cl), length(cl), replace = TRUE)]
      idx <- unlist(lapply(chosen, function(g) which(data[[cluster]] == g)), use.names = FALSE)
    }
    res <- .pls_boot_capture(fit, idx, routes, extended)
    if (!is.null(res$value)) {
      if (!setequal(names(res$value), names(theta0))) .pls_abort("Bootstrap refit statistic identifiers differ from reference.")
      draws[b, names(res$value)] <- res$value
    }
    records[[b]] <- data.frame(replicate=b, n_rows=length(idx),
      n_distinct_units=if (unit=="case") length(unique(idx)) else length(unique(data[[cluster]][idx])),
      status=res$stage, sign_flips=res$flips, n_finite=sum(is.finite(draws[b,])),
      warning=res$warning, error=res$error, stringsAsFactors=FALSE)
  }
  alpha <- (1 - level) / 2
  ci <- matrix(NA_real_, nrow = length(theta0), ncol = 2,
               dimnames = list(names(theta0), c("conf_low", "conf_high")))
  jack <- NULL; jack_records <- NULL
  if (interval == "bca") {
    if (n > 500L) .pls_warn("BCa requires jackknife refits and may be expensive for n > 500.")
    units <- if (unit == "cluster") lapply(cl, function(g) which(data[[cluster]] == g)) else as.list(seq_len(n))
    jack <- matrix(NA_real_, nrow = length(units), ncol = length(theta0), dimnames = list(NULL, names(theta0)))
    jack_logs <- vector("list", length(units))
    for (i in seq_along(units)) {
      res <- .pls_boot_capture(fit, setdiff(seq_len(n), units[[i]]), routes, extended)
      if (!is.null(res$value)) {
        if (!setequal(names(res$value), names(theta0))) .pls_abort("Jackknife statistic identifiers differ from reference.")
        jack[i, names(res$value)] <- res$value
      }
      jack_logs[[i]] <- data.frame(unit_id=i, unit_label=if(unit=="cluster") as.character(cl[i]) else as.character(fit$native$preprocessing$rows_used[i]),
        n_removed=length(units[[i]]), status=res$stage, sign_flips=res$flips,
        warning=res$warning, error=res$error, stringsAsFactors=FALSE)
    }
    jack_records <- do.call(rbind, jack_logs)
  }
  for (j in seq_along(theta0)) {
    b <- draws[, j]
    nv <- sum(is.finite(b))
    if (!is.finite(theta0[j]) || nv < min_valid || nv/R < min_valid_fraction) next
    if (interval == "percentile") ci[j, ] <- .pls_quantile(b, c(alpha, 1 - alpha))
    if (interval == "basic") {
      q <- .pls_quantile(b, c(1 - alpha, alpha)); ci[j, ] <- 2 * theta0[j] - q
    }
    if (interval == "bca") ci[j, ] <- .pls_bca_limits(theta0[j], b, jack[, j], level)
  }
  valid_fraction <- colMeans(is.finite(draws))
  records <- do.call(rbind, records)
  if (any(valid_fraction < 1)) .pls_warn("Some bootstrap statistics are undefined or refits failed; inspect valid_fraction and replicate_diagnostics before interpreting intervals.")
  if (any(!is.finite(ci))) .pls_warn("Some confidence intervals are undefined; inspect resampling diagnostics.")
  parts <- sub("::.*$", "", names(theta0))
  labels <- sub("^[^:]+::", "", names(theta0))
  tab <- data.frame(parameter = names(theta0), component = parts, label = labels,
                    estimate = as.numeric(theta0), valid_fraction = valid_fraction,
                    boot_mean = apply(draws, 2, function(z) if(any(is.finite(z))) mean(z[is.finite(z)]) else NA_real_),
                    boot_se = apply(draws, 2, function(z) if(sum(is.finite(z))>=2L) stats::sd(z[is.finite(z)]) else NA_real_),
                    conf_low = ci[, 1], conf_high = ci[, 2], stringsAsFactors = FALSE)
  tab$n_valid <- colSums(is.finite(draws)); tab$n_failed <- R-tab$n_valid
  tab$CI_status <- ifelse(!is.finite(tab$estimate), "undefined_reference",
    ifelse(tab$n_valid<min_valid | tab$valid_fraction<min_valid_fraction, "insufficient_draws",
      ifelse(is.finite(tab$conf_low) & is.finite(tab$conf_high), "available", "undefined_interval")))
  structure(list(engine = "native", reference = .pls_boot_reference(fit), draws = draws, table = tab, R = R, seed = seed,
                 level = level, interval = interval, unit = unit,
                 # Record the grouping actually used, not the column name, so the
                 # object can be audited. The name is kept separately.
                 cluster = if (identical(unit, "cluster")) data[[cluster]] else NULL,
                 cluster_name = if (identical(unit, "cluster")) cluster else NULL,
                 n_clusters = if (identical(unit, "cluster")) length(cl) else NULL,
                 convergence_fraction = mean(apply(is.finite(draws[,primary_keys,drop=FALSE]), 1, all)),
                 complete_draw_fraction=mean(apply(is.finite(draws),1,all)),
                 refit_success_fraction=mean(records$status=="ok"),
                 n_units=n_units, extended=extended, min_valid=min_valid,
                 min_valid_fraction=min_valid_fraction, max_paths=max_paths,
                 replicate_diagnostics=records, jackknife_diagnostics=jack_records,
                 jackknife_draws=jack), class = "plssem_bootstrap")
}

#' Print bootstrap results
#'
#' Prints the bootstrap settings and the first rows of the interval table.
#' @param x Bootstrap object.
#' @param ... Unused.
#' @return The bootstrap object `x`, invisibly.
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
#' print(boot)
#' @export
print.plssem_bootstrap <- function(x, ...) {
  cat("<plsSEMflow bootstrap>
")
  cat("Engine:", x$engine, "| R:", x$R, "| CI:", x$interval, "| level:", x$level, "
")
  if (!is.null(x$table)) print(utils::head(x$table, 12), row.names = FALSE)
  invisible(x)
}

#' Extract bootstrap intervals
#'
#' Returns the interval table stored in a bootstrap object, optionally restricted to one parameter component.
#' @param boot Bootstrap object.
#' @param component Optional parameter family, such as `path`, `loading`, `weight`,
#'   `HTMT`, `HTMT2`, `R2`, `R2_adjusted`, `f2`, `alpha`, `rhoC`, `AVE`,
#'   `specific_indirect`, `total_indirect`, or `total` (extended bootstrap).
#' @return Data frame of intervals.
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
#' pls_boot_ci(boot, component = "path")
#' @export
pls_boot_ci <- function(boot, component = NULL) {
  if (!inherits(boot, "plssem_bootstrap")) .pls_abort("Expected a plssem_bootstrap object.")
  if (boot$engine != "native") .pls_abort("Unified CI extraction is currently available for native bootstrap objects; use cSEM::infer() for cSEM bootstrap results.")
  out <- boot$table
  if (!is.null(component)) out <- out[out$component %in% component, , drop = FALSE]
  out
}
