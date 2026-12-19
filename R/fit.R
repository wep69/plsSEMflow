#' Inspect available engines and features
#'
#' Reports which estimation engines are installed and what each one is
#' intended and validated for, so a workflow can choose an engine before
#' calling [pls_fit()].
#'
#' @return A data frame with installation status, version, validation tier, intended use and implemented point-extraction routes. IPMA/MICOM API flags indicate exported functions, not validated support. External routes remain runtime unvalidated.
#' @examples
#' caps <- pls_capabilities()
#' caps[, c("engine", "installed", "tier")]
#' @export
pls_capabilities <- function() {
  engines <- data.frame(
    engine = c("native", "cSEM", "seminr", "plssem", "plspm", "blavaan", "reticulate"),
    package = c(NA, "cSEM", "seminr", "plssem", "plspm", "blavaan", "reticulate"),
    tier = c(1L, 1L, 1L, 2L, 2L, 2L, 3L),
    role = c(
      "Continuous linear PLS-PM core, bootstrap, diagnostics and teaching",
      "Composite/factor PLS, PLSc, nonlinear, MICOM, MGD, CVPAT, endogeneity",
      "PLS/PLSc workflow, interactions, bootstrap and prediction",
      "Ordinal, nonlinear and multilevel PLS/PLSc",
      "Classical PLS-PM, nonmetric and REBUS workflows",
      "Bayesian covariance-based SEM companion analysis",
      "Optional Python interoperability"
    ), stringsAsFactors = FALSE
  )
  engines$installed <- vapply(engines$package, function(p) is.na(p) || requireNamespace(p, quietly = TRUE), logical(1))
  engines$version <- vapply(engines$package,function(p) {
    if(is.na(p) || !requireNamespace(p,quietly=TRUE)) return(NA_character_)
    as.character(utils::packageVersion(p))
  },character(1))
  engines$unified_points <- c("paths/loadings/weights/r2/scores", "paths/loadings/weights/r2/scores",
    "paths/loadings/weights/r2/scores", "paths/loadings/r2", "paths/loadings/weights/r2/scores", "none", "none")
  engines$unified_diagnostics <- c(rep("input alpha/HTMT/HTMT2/Mode B VIF; path-product effects",5),rep("none",2))
  engines$unified_intervals <- c("native", "path percentile/basic; runtime pending",rep("none",5))
  engines$ipma_api <- engines$micom_api <- rep(FALSE,nrow(engines))
  if(engines$installed[engines$engine=="cSEM"]) {
    ex <- getNamespaceExports("cSEM")
    engines$ipma_api[engines$engine=="cSEM"] <- "doIPMA" %in% ex
    engines$micom_api[engines$engine=="cSEM"] <- "testMICOM" %in% ex
  }
  engines$validation <- c("native; runtime pending",rep("external schema; runtime pending",4),rep("companion only",2))
  engines
}

.pls_choose_engine <- function(model, data, estimator, engine, ordered = NULL, multilevel = FALSE) {
  if (!identical(engine, "auto")) return(engine)
  if (isTRUE(multilevel) || length(ordered)) {
    if (requireNamespace("plssem", quietly = TRUE)) return("plssem")
  }
  if (identical(estimator, "PLSc") && requireNamespace("cSEM", quietly = TRUE)) return("cSEM")
  if (identical(estimator, "PLSc") && !.pls_is_advanced(model) && requireNamespace("seminr", quietly = TRUE)) return("seminr")
  if (.pls_is_advanced(model)) {
    if (requireNamespace("cSEM", quietly = TRUE)) return("cSEM")
    if (requireNamespace("plssem", quietly = TRUE)) return("plssem")
  }
  "native"
}

#' Fit a PLS-SEM model
#'
#' Estimates a `plssem_model` on a data frame with the selected engine. The
#' native engine needs no extra package; external engines require their
#' suggested package to be installed.
#'
#' @param model A model created with `pls_model()`.
#' @param data Data frame.
#' @param engine Estimation engine: `auto`, `native`, `cSEM`, `seminr`, `plssem`, or `plspm`.
#' @param estimator `PLS` or `PLSc`.
#' @param bootstrap Logical. If `TRUE`, bootstrap after fitting.
#' @param R Number of bootstrap replications chosen by the user.
#' @param seed Optional reproducibility seed.
#' @param level Confidence level.
#' @param interval Bootstrap interval method.
#' @param ordered Optional ordered indicator names for compatible backends.
#' @param multilevel Logical. If TRUE, the generic DSL fit refuses estimation;
#'   use [pls_multilevel()] with explicit level and cluster syntax.
#' @details The native engine estimates recursive first-order PLS-PM, not
#'   common-factor PLSc. Ordered indicators are delegated to plssem. The
#'   generic plssem adapter translates reflective first-order constructs only.
#'   Unified bootstrap is available for native and cSEM; use dedicated
#'   backend workflows for other bootstrap implementations. Unsupported
#'   model translations are refused or explicitly flagged.
#' @param ... Additional arguments passed to the selected backend.
#' @return A `plssem_fit` object.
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
#' print(fit)
#' # Small bootstrap for illustration; use many more replications in practice.
#' fit_boot <- pls_fit(m, d, engine = "native", bootstrap = TRUE,
#'                     R = 49L, seed = 1L)
#' fit_boot$bootstrap$R
#' @export
pls_fit <- function(model, data, engine = c("auto", "native", "cSEM", "seminr", "plssem", "plspm"),
                    estimator = c("PLS", "PLSc"), bootstrap = FALSE, R = 999L,
                    seed = NULL, level = 0.95, interval = c("percentile", "basic", "bca"),
                    ordered = NULL, multilevel = FALSE, ...) {
  engine <- match.arg(engine); estimator <- match.arg(estimator); interval <- match.arg(interval)
  .pls_validate_model(model, data)
  if (!is.logical(multilevel) || length(multilevel)!=1L || is.na(multilevel)) .pls_abort("multilevel must be TRUE or FALSE.")
  if (!is.logical(bootstrap) || length(bootstrap)!=1L || is.na(bootstrap)) .pls_abort("bootstrap must be TRUE or FALSE.")
  if (!is.null(ordered) && (!is.character(ordered) || anyNA(ordered) || anyDuplicated(ordered) || !all(ordered %in% .pls_manifest_names(model)))) .pls_abort("ordered must identify unique manifest indicators.")
  # An ordered factor is itself an explicit declaration, not a numeric score.
  auto_ordered <- .pls_manifest_names(model)[vapply(data[.pls_manifest_names(model)], is.ordered, logical(1))]
  ordered <- unique(c(ordered, auto_ordered))
  chosen <- .pls_choose_engine(model, data, estimator, engine, ordered, multilevel)
  audit <- list(requested_engine = engine, selected_engine = chosen, estimator = estimator,
                timestamp = as.character(Sys.time()), ordered = ordered, multilevel = multilevel)
  cs <- model$measurement$constructs
  rt <- vapply(model$structural$relations, `[[`, character(1), "type")
  if (isTRUE(multilevel) && chosen != "native") .pls_abort("Multilevel syntax cannot be inferred from this DSL. Use pls_multilevel() with explicit level and cluster specifications.")
  if (length(ordered) && !chosen %in% c("native", "plssem")) .pls_abort("This adapter does not support ordered indicators; use plssem.")
  if ("cluster" %in% rt && chosen != "native") .pls_abort("Cluster relation is not translated by this adapter. Use explicit cluster-aware workflow.")
  if (isTRUE(bootstrap) && !chosen %in% c("native","cSEM")) .pls_abort("Unified bootstrap is currently implemented for native and cSEM engines.")
  if (chosen %in% c("cSEM", "plssem")) {
    nm <- c(.pls_construct_names(model), .pls_manifest_names(model))
    if (any(make.names(nm) != nm)) .pls_abort("This syntax adapter requires syntactically valid R-style construct and indicator names.")
    mods <- Filter(function(x) x$type == "moderation", model$structural$relations)
    if (any(vapply(mods, function(x) x$method != "two_stage", logical(1))))
      .pls_abort("Requested moderation construction is not translated by this adapter.")
    if (length(mods)) {
      .pls_warn("Moderation is translated as backend nonlinear syntax; the declared two-stage interaction construction is not guaranteed equivalent.")
      audit$moderation_translation <- "backend nonlinear syntax; two-stage equivalence unverified"
    }
  }
  audit$input_missing <- vapply(data[.pls_manifest_names(model)], function(z) sum(is.na(z)), integer(1))
  audit$missing_policy_requested <- if(chosen=="native") "see native preprocessing" else if(chosen=="plssem" && "missing" %in% names(list(...))) as.character(list(...)$missing) else "backend default or backend-specific arguments; inspect backend output"
  if(chosen!="native" && any(audit$input_missing>0L)) .pls_warn("Missing indicators: verify backend missing-data policy and actual analysis rows before comparison or inference.")
  backend <- NULL; native <- NULL

  if (chosen == "native") {
    if (length(ordered) || isTRUE(multilevel)) .pls_abort("Native engine does not support ordered or multilevel models.")
    if (estimator == "PLSc") .pls_abort("The native engine estimates PLS-PM, not PLSc. Install cSEM/seminr or choose estimator='PLS'.")
    native <- .pls_native_fit(model, data, ...)
    if (!isTRUE(native$converged)) .pls_warn("Native estimation did not converge; results are provisional and bootstrap is unavailable.")
  } else if (chosen == "cSEM") {
    .pls_require("cSEM", "for the cSEM backend.")
    hoc <- Filter(function(x) x$type == "higher_order", cs)
    approaches <- unique(vapply(hoc, `[[`, character(1), "approach"))
    if (length(approaches)>1L || "repeated" %in% approaches) .pls_abort("The cSEM adapter cannot translate these higher-order approaches.")
    modes <- stats::setNames(lapply(cs, function(x) if (x$mode == "A") "modeA" else "modeB"), .pls_construct_names(model))
    args <- list(.data = data, .model = pls_syntax(model, dialect = "cSEM"), .approach_weights = "PLS-PM",
                 .disattenuate = identical(estimator, "PLSc"), .PLS_modes=modes, ...)
    if (length(approaches) && ".approach_2ndorder" %in% names(args)) .pls_abort("Higher-order approach is already declared in the model.")
    if (length(approaches)) args$.approach_2ndorder <- if (approaches == "two_stage") "2stage" else "mixed"
    if (anyDuplicated(names(args))) .pls_abort("Duplicated cSEM arguments conflict with the declared model.")
    backend <- do.call(cSEM::csem, args)
  } else if (chosen == "plssem") {
    .pls_require("plssem", "for ordinal, nonlinear, or multilevel PLS-SEM.")
    if (any(vapply(cs, function(x) x$type != "reflective", logical(1)))) .pls_abort("The plssem DSL adapter currently supports reflective first-order constructs only; composite modes and higher-order models are not translated.")
    args <- c(list(syntax=pls_syntax(model, dialect="plssem"), data=data, ordered=ordered,
                   consistent=identical(estimator,"PLSc")), list(...))
    if (anyDuplicated(names(args))) .pls_abort("Duplicated plssem arguments conflict with the declared estimator.")
    backend <- do.call(plssem::pls, args)
  } else if (chosen == "seminr") {
    if (.pls_is_advanced(model) || length(ordered) || isTRUE(multilevel)) .pls_abort("Current seminr adapter does not translate this advanced specification.")
    .pls_require("seminr", "for the SEMinR backend.")
    backend <- .pls_fit_seminr(model, data, estimator = estimator, ...)
  } else if (chosen == "plspm") {
    if (estimator == "PLSc" || .pls_is_advanced(model) || length(ordered) || isTRUE(multilevel)) .pls_abort("plspm adapter does not support this requested specification or estimator.")
    .pls_require("plspm", "for the plspm backend.")
    backend <- .pls_fit_plspm(model, data, ...)
  }

  audit$backend_version <- if (chosen == "native") NA_character_ else as.character(utils::packageVersion(chosen))
  out <- structure(list(
    call = match.call(), model = model, data = data, engine = chosen, estimator = estimator,
    native = native, backend = backend, audit = audit, bootstrap = NULL
  ), class = "plssem_fit")
  if (isTRUE(bootstrap)) out$bootstrap <- pls_bootstrap(out, R = R, seed = seed, level = level, interval = interval)
  out
}

#' Print a fitted PLS-SEM model
#'
#' Prints the engine, estimator, and, for native fits, the number of
#' observations used, convergence information, and path estimates.
#'
#' @param x A `plssem_fit`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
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
#' print(fit)
#' @export
print.plssem_fit <- function(x, ...) {
  cat("<plsSEMflow fit>
")
  cat("Engine:", x$engine, "| Estimator:", x$estimator, "
")
  if (identical(x$engine, "native")) {
    cat("Observations used:", x$native$preprocessing$n_used, "
")
    cat("Iterations:", x$native$iterations, "| Converged:", x$native$converged, "
")
    if (nrow(x$native$paths)) print(x$native$paths, row.names = FALSE)
  } else {
    cat("Backend object class:", paste(class(x$backend), collapse = ", "), "
")
    cat("Use pls_backend_object() for backend-specific post-estimation.
")
  }
  invisible(x)
}

#' Extract the raw backend object
#'
#' Returns the underlying estimation result (the native result list, or the
#' external backend object) for backend-specific post-estimation.
#'
#' @param fit A fitted model.
#' @return Raw backend result or native result list.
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
#' obj <- pls_backend_object(fit)
#' names(obj)
#' @export
pls_backend_object <- function(fit) {
  .pls_check_fit(fit)
  if (identical(fit$engine, "native")) fit$native else fit$backend
}

#' Extract latent/composite scores
#'
#' Returns the estimated construct scores, one column per construct.
#'
#' @param fit A fitted model.
#' @return Data frame of construct scores when available. External scores retain backend row order and scale, without a verified input-row mapping.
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
#' head(pls_scores(fit))
#' @export
pls_scores <- function(fit) {
  .pls_check_fit(fit)
  if (fit$engine == "native") return(fit$native$scores)
  pls_backend_table(fit, "scores")
}
