# Optional bootstrap diagnostics, evaluated on the same native refit.
.pls_boot_named <- function(component, label, value) {
  if (!length(value)) return(stats::setNames(numeric(), character()))
  stats::setNames(as.numeric(value), paste0(component, "::", label))
}

.pls_boot_extended <- function(fit, native, primary, routes) {
  # Use the same diagnostic definitions as the point-estimate API. These
  # diagnostics are invariant to construct orientation (unlike path products).
  ff <- fit; ff$native <- native
  m <- pls_measurement_assess(ff); s <- pls_structural_assess(ff)
  out <- numeric()
  for (metric_boot in c("alpha", "rhoC", "AVE")) {
    out <- c(out, .pls_boot_named(metric_boot, m$reliability$construct,
                                 m$reliability[[metric_boot]]))
  }
  for (metric_boot in c("HTMT", "HTMT2")) {
    h <- .pls_measure_pairs(if (metric_boot == "HTMT") m$htmt else m$htmt2, metric_boot)
    out <- c(out, .pls_boot_named(metric_boot, paste(h$construct, h$target, sep=" ~ "), h$estimate))
  }
  r <- s$r2[s$r2$construct %in% native$paths$to, , drop=FALSE]
  out <- c(out, .pls_boot_named("R2", r$construct, r$R2),
           .pls_boot_named("R2_adjusted", r$construct, r$R2_adjusted),
           .pls_boot_named("f2", paste(s$f2$from, s$f2$to, sep=" -> "), s$f2$f2))
  if (length(routes)) {
    # Route edge indices refer to the original fit's path order; match by key.
    p <- fit$native$paths
    path_values <- unname(primary[paste0("path::", p$from, " -> ", p$to)])
    values <- vapply(routes, function(route) prod(path_values[route$edges]), numeric(1))
    indirect <- lengths(lapply(routes, function(route) route$edges)) > 1L
    ids <- which(indirect)
    if (length(ids)) out <- c(out, .pls_boot_named("specific_indirect",
      vapply(routes[ids], function(route) paste(route$nodes, collapse=" -> "), character(1)), values[ids]))
    pairs <- unique(data.frame(from=vapply(routes, function(route) route$from, character(1)),
                               to=vapply(routes, function(route) route$to, character(1))))
    for (k in seq_len(nrow(pairs))) {
      same <- vapply(routes, function(route) route$from == pairs$from[k] && route$to == pairs$to[k], logical(1))
      label <- paste(pairs$from[k], pairs$to[k], sep=" -> ")
      if (any(same & indirect)) out <- c(out, .pls_boot_named("total_indirect", label, sum(values[same & indirect])))
      out <- c(out, .pls_boot_named("total", label, sum(values[same])))
    }
  }
  out[!is.finite(out)] <- NA_real_
  out
}

.pls_boot_capture <- function(fit, idx, routes=NULL, extended=FALSE) {
  warnings <- character(); error <- ""; stage <- "refit"; flips <- NA_integer_
  value <- tryCatch(withCallingHandlers({
    f <- do.call(.pls_native_fit, c(list(model=fit$model,
      data=fit$native$data_used[idx, , drop=FALSE]), fit$native$settings))
    if (!isTRUE(f$converged)) .pls_abort("Bootstrap refit did not converge.")
    stage <- "alignment"
    signs <- .pls_boot_signs(f, fit$native)
    flips <- sum(signs < 0)
    primary <- .pls_boot_extract(f, fit$native, signs=signs)
    if (anyDuplicated(names(primary)) || any(!is.finite(primary)))
      .pls_abort("Nonfinite or ambiguous primary bootstrap estimates.")
    stage <- "diagnostics"
    result <- if (extended) c(primary, .pls_boot_extended(fit, f, primary, routes)) else primary
    if (anyDuplicated(names(result))) .pls_abort("Ambiguous bootstrap statistic identifiers.")
    stage <- "ok"
    result
  }, warning=function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error=function(e) {error <<- conditionMessage(e); NULL})
  list(value=value, stage=stage, flips=flips, warning=paste(unique(warnings), collapse=" | "), error=error)
}
