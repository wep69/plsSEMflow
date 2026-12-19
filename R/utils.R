# Internal utilities -------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

.pls_abort <- function(..., call. = FALSE) {
  stop(paste0(...), call. = call.)
}

.pls_warn <- function(..., call. = FALSE) {
  warning(paste0(...), call. = call.)
}

# Snapshot and restore the caller's RNG state, so that an exported function
# which accepts `seed` does not silently rewind the stream of the code that
# called it. Without this, a Monte Carlo loop becomes dependent on how many
# draws happened before it, and every repetition has to be told its own seed
# just to stay independent.
#
# Usage inside the exported function:
#   st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
#   if (!is.null(seed)) set.seed(seed)
.pls_rng_save <- function() {
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) return(NULL)
  get(".Random.seed", envir = .GlobalEnv)
}

.pls_rng_restore <- function(state) {
  if (is.null(state)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  } else {
    assign(".Random.seed", state, envir = .GlobalEnv)
  }
  invisible(NULL)
}

.pls_require <- function(pkg, reason = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    msg <- paste0("Optional package '", pkg, "' is required")
    if (!is.null(reason)) msg <- paste0(msg, " ", reason)
    .pls_abort(msg, ". Install it explicitly to use this backend or feature.")
  }
  invisible(TRUE)
}

.pls_check_numeric <- function(data, vars) {
  bad <- vars[!vapply(data[vars], function(z) is.numeric(z) && !is.complex(z) && is.null(dim(z)) && !is.factor(z), logical(1))]
  if (length(bad)) {
    .pls_abort("The native engine requires numeric indicators. Non-numeric: ",
               paste(bad, collapse = ", "), ".")
  }
  invisible(TRUE)
}

.pls_standardize <- function(x) {
  x <- as.matrix(x)
  mu <- colMeans(x, na.rm = TRUE)
  s <- apply(x, 2, stats::sd, na.rm = TRUE)
  if (any(!is.finite(s) | s <= .Machine$double.eps)) {
    bad <- colnames(x)[!is.finite(s) | s <= .Machine$double.eps]
    .pls_abort("Zero or undefined variance in indicator(s): ", paste(bad, collapse = ", "), ".")
  }
  z <- sweep(sweep(x, 2, mu, "-"), 2, s, "/")
  if (any(!is.finite(z))) .pls_abort("Nonfinite values after standardization.")
  list(z = z, center = mu, scale = s)
}

.pls_std_vec <- function(x) {
  s <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(s) || s <= .Machine$double.eps) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

.pls_safe_solve <- function(A, b = NULL) {
  if (is.null(b)) {
    tryCatch(solve(A), error = function(e) qr.solve(A))
  } else {
    tryCatch(solve(A, b), error = function(e) qr.solve(A, b))
  }
}

.pls_quantile <- function(x, probs) {
  stats::quantile(x[is.finite(x)], probs = probs, names = FALSE, type = 7, na.rm = TRUE)
}

.pls_construct_names <- function(model) {
  vapply(model$measurement$constructs, `[[`, character(1), "name")
}

.pls_manifest_names <- function(model) {
  cs <- model$measurement$constructs
  cs <- cs[!vapply(cs, function(x) identical(x$type, "higher_order"), logical(1))]
  unique(unlist(lapply(cs, `[[`, "indicators"), use.names = FALSE))
}

.pls_endogenous <- function(model) {
  p <- .pls_paths_df(model)
  unique(p$to)
}

.pls_exogenous <- function(model) {
  setdiff(.pls_construct_names(model), .pls_endogenous(model))
}

.pls_paths_df <- function(model) {
  rel <- model$structural$relations
  rows <- list()
  for (r in rel) {
    if (identical(r$type, "path")) {
      rows[[length(rows) + 1L]] <- data.frame(from = r$from, to = r$to, relation = "direct", stringsAsFactors = FALSE)
    } else if (identical(r$type, "mediation")) {
      rows[[length(rows) + 1L]] <- data.frame(from = c(r$from, r$via), to = c(r$via, r$to), relation = "mediation_component", stringsAsFactors = FALSE)
      if (isTRUE(r$direct)) rows[[length(rows) + 1L]] <- data.frame(from = r$from, to = r$to, relation = "direct", stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(data.frame(from = character(), to = character(), relation = character()))
  out <- do.call(rbind, rows)
  out[!duplicated(out[c("from", "to")]), , drop = FALSE]
}

# Validate the recursive graph without assuming construct declaration order.
.pls_topological <- function(nodes, from, to) {
  remaining <- nodes; ordered <- character()
  while (length(remaining)) {
    ready <- remaining[!remaining %in% to[from %in% remaining]]
    if (!length(ready)) .pls_abort("Cyclic structural or hierarchical specification is not supported.")
    ordered <- c(ordered, ready); remaining <- setdiff(remaining, ready)
  }
  ordered
}

.pls_names_valid <- function(x, scalar = FALSE) {
  is.character(x) && length(x) > 0L && (!scalar || length(x) == 1L) &&
    !anyNA(x) && all(nzchar(trimws(x)))
}

.pls_validate_model <- function(model, data = NULL) {
  if (!inherits(model, "plssem_model")) .pls_abort("'model' must be created with pls_model().")
  cs <- model$measurement$constructs
  if (!length(cs) || !all(vapply(cs, inherits, logical(1), "plssem_construct")))
    .pls_abort("Invalid or empty measurement specification.")
  for (cst in cs) {
    if (!.pls_names_valid(cst$name, TRUE)) .pls_abort("Each construct needs one non-empty name.")
    if (!.pls_names_valid(cst$indicators) || anyDuplicated(cst$indicators))
      .pls_abort("Indicators or dimensions must be non-empty and unique within construct: ", cst$name)
    if (!cst$type %in% c("reflective", "composite", "formative", "higher_order") || !cst$mode %in% c("A", "B"))
      .pls_abort("Invalid construct type or mode: ", cst$name)
  }
  cn <- .pls_construct_names(model)
  if (anyDuplicated(cn)) .pls_abort("Construct names must be unique.")
  manifest <- .pls_manifest_names(model)
  if (length(intersect(cn, manifest))) .pls_abort("Construct and indicator names must be distinct.")
  hf <- ht <- character()
  for (cst in cs) if (identical(cst$type, "higher_order")) {
    if (length(cst$indicators) < 2L || !all(cst$indicators %in% cn))
      .pls_abort("Higher-order construct needs at least two known dimensions: ", cst$name)
    hf <- c(hf, cst$indicators); ht <- c(ht, rep(cst$name, length(cst$indicators)))
  }
  .pls_topological(cn, hf, ht)
  from <- to <- clusters <- character()
  for (r in model$structural$relations) {
    if (!inherits(r, "plssem_relation")) .pls_abort("Invalid structural relation.")
    fields <- switch(r$type, path=c("from","to"), mediation=c("from","via","to"),
                     moderation=c("predictor","moderator","outcome"),
                     quadratic=c("predictor","outcome"), nonlinear=c("predictor","outcome"), cluster="cluster")
    if (is.null(fields) || !all(vapply(r[fields], .pls_names_valid, logical(1), scalar=TRUE)))
      .pls_abort("Invalid structural relation fields.")
    vals <- unlist(r[fields], use.names=FALSE)
    if (r$type == "cluster") { clusters <- c(clusters, vals); next }
    if (!all(vals %in% cn)) .pls_abort("Unknown constructs in structural model: ", paste(setdiff(vals, cn), collapse=", "))
    if (anyDuplicated(vals)) .pls_abort("Self paths or repeated roles in a structural relation are not supported.")
    if (r$type == "nonlinear" && (!is.numeric(r$degree) || length(r$degree)!=1L || !is.finite(r$degree) || r$degree<2 || r$degree!=floor(r$degree)))
      .pls_abort("Nonlinear degree must be an integer >= 2.")
    if (r$type == "mediation") { from <- c(from, vals[1:2]); to <- c(to, vals[2:3]) }
    else { from <- c(from, utils::head(vals,-1L)); to <- c(to, rep(utils::tail(vals,1L),length(vals)-1L)) }
  }
  .pls_topological(cn, from, to)
  if (!is.null(data)) {
    if (!is.data.frame(data) || nrow(data)<3L || anyNA(names(data)) || anyDuplicated(names(data)))
      .pls_abort("Data must be a data frame with at least three rows and unique column names.")
    missing <- setdiff(c(manifest,clusters), names(data))
    if (length(missing)) .pls_abort("Missing indicators or cluster columns in data: ", paste(missing, collapse=", "), ".")
  }
  invisible(TRUE)
}

.pls_is_advanced <- function(model) {
  reltypes <- vapply(model$structural$relations, `[[`, character(1), "type")
  any(reltypes %in% c("moderation", "quadratic", "nonlinear", "cluster")) ||
    any(vapply(model$measurement$constructs, function(x) identical(x$type, "higher_order"), logical(1)))
}

.pls_check_fit <- function(x) {
  if (!inherits(x, "plssem_fit")) .pls_abort("Expected a 'plssem_fit' object.")
  invisible(TRUE)
}

.pls_ci_label <- function(est, low, high, digits = 2) {
  paste0(formatC(est, digits = digits, format = "f"), " [",
         formatC(low, digits = digits, format = "f"), ", ",
         formatC(high, digits = digits, format = "f"), "]")
}

# Legacy communication routes must not attach uncertainty from another fit.
.pls_check_boot_reference <- function(fit, boot) {
  .pls_check_fit(fit)
  if (!inherits(boot,"plssem_bootstrap") || !identical(boot$engine,fit$engine))
    .pls_abort("Bootstrap provenance mismatch; regenerate from this fit.")
  ref <- switch(fit$engine, native=.pls_boot_reference(fit), cSEM=.pls_csem_reference(fit), NULL)
  if (is.null(ref) || is.null(boot$reference) || !identical(boot$reference,ref))
    .pls_abort("Bootstrap provenance mismatch or missing; regenerate from this fit.")
  invisible(TRUE)
}
