# Optional backend adapters ------------------------------------------------

.pls_fit_seminr <- function(model, data, estimator = "PLS", ...) {
  .pls_require("seminr")
  cs <- model$measurement$constructs
  if (any(vapply(cs, function(x) x$type == "higher_order", logical(1)))) {
    .pls_abort("Use the cSEM or plssem backend for higher-order models in this development version.")
  }
  mm_calls <- vector("list", length(cs))
  for (i in seq_along(cs)) {
    inds <- cs[[i]]$indicators
    ## seminr::reflective()/composite() accept the indicator names directly;
    ## arbitrary names (e.g. soil_om) must not be rejected.
    item_spec <- inds
    mm_calls[[i]] <- if (cs[[i]]$type == "reflective" && estimator == "PLSc") {
      seminr::reflective(cs[[i]]$name, item_spec)
    } else {
      seminr::composite(cs[[i]]$name, item_spec, weights = if (cs[[i]]$mode == "A") seminr::mode_A else seminr::mode_B)
    }
  }
  mm <- do.call(seminr::constructs, mm_calls)
  p <- .pls_paths_df(model)
  rel <- list()
  if (nrow(p)) {
    by_to <- split(p$from, p$to)
    rel <- lapply(names(by_to), function(to) seminr::paths(from = unique(by_to[[to]]), to = to))
  }
  sm <- do.call(seminr::relationships, rel)
  seminr::estimate_pls(data = data, measurement_model = mm, structural_model = sm, ...)
}

.pls_fit_plspm <- function(model, data, ...) {
  .pls_require("plspm")
  cn <- .pls_construct_names(model)
  p <- .pls_paths_df(model)
  cn <- .pls_topological(cn, p$from, p$to)
  inner <- matrix(0, length(cn), length(cn), dimnames = list(cn, cn))
  if (nrow(p)) for (i in seq_len(nrow(p))) inner[p$to[i], p$from[i]] <- 1
  cs <- model$measurement$constructs[match(cn, .pls_construct_names(model))]
  blocks <- lapply(cs, `[[`, "indicators")
  modes <- vapply(cs, function(x) if (x$mode == "A") "A" else "B", character(1))
  plspm::plspm(data, inner, blocks, modes = modes, ...)
}

#' Run cSEM post-estimation assessment
#'
#' Thin adapter around `cSEM::assess()` for a fit estimated with
#' `engine = "cSEM"`; the backend assessment object is returned unchanged.
#' @param fit A `plssem_fit` estimated with cSEM.
#' @param ... Passed to `cSEM::assess()`.
#' @return cSEM assessment object.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   fit_csem <- pls_fit(m, d, engine = "cSEM")
#'   pls_csem_assess(fit_csem)
#' }
#' @export
pls_csem_assess <- function(fit, ...) {
  .pls_check_fit(fit); if (fit$engine != "cSEM") .pls_abort("fit must use engine='cSEM'.")
  .pls_require("cSEM")
  cSEM::assess(fit$backend, ...)
}

#' Run cSEM CVPAT
#'
#' CVPAT compares predictive losses of two models evaluated on the same data.
#' Earlier and later stages of different data sets are not the intended comparison.
#' `cSEM::testCVPAT()` takes both as `.object1` and `.object2`.
#'
#' @param fit A cSEM-backed fit, or a list of two cSEM-backed fits.
#' @param fit2 Optional second cSEM-backed fit, when `fit` is a single object.
#' @param ... Passed to `cSEM::testCVPAT()`.
#' @return Backend test result.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   m2 <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"),
#'                    pls_path("SOIL", "YIELD"))
#'   )
#'   fit1 <- pls_fit(m, d, engine = "cSEM")
#'   fit2 <- pls_fit(m2, d, engine = "cSEM")
#'   pls_cvpat(fit1, fit2)
#' }
#' @export
pls_cvpat <- function(fit, fit2 = NULL, ...) {
  if (is.list(fit) && !inherits(fit, "plssem_fit")) {
    fit2 <- fit[[2]]
    fit  <- fit[[1]]
  }
  .pls_check_fit(fit)
  if (fit$engine != "cSEM") .pls_abort("CVPAT currently requires a cSEM-backed fit.")
  if (is.null(fit2)) {
    .pls_abort(paste(
      "CVPAT compares predictive validity of two models on the same data and needs two fits.",
      "Call pls_cvpat(fit1, fit2) or pls_cvpat(list(fit1, fit2))."))
  }
  .pls_check_fit(fit2)
  if (fit2$engine != "cSEM") .pls_abort("Both CVPAT fits must be cSEM-backed.")
  if (!identical(fit$data, fit2$data)) .pls_abort("CVPAT requires both models to be fitted to the same data in the same row order.")
  .pls_require("cSEM")
  cSEM::testCVPAT(fit$backend, fit2$backend, ...)
}

#' Run MICOM using cSEM
#'
#' Adapter around `cSEM::testMICOM()` for a multigroup cSEM fit, for example
#' estimated with `pls_fit(..., engine = "cSEM", .id = "system")`.
#' @details Assess configural invariance qualitatively before testing. Permutation assumes exchangeable independent units; no cluster-aware MICOM is implemented.
#' @param fit A cSEM multigroup fit.
#' @param R Number of permutation runs selected by the user.
#' @param seed Optional seed.
#' @param ... Additional backend arguments.
#' @return MICOM result.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   fit_group <- pls_fit(m, d, engine = "cSEM", .id = "system")
#'   pls_micom(fit_group, R = 99, seed = 1)
#' }
#' @export
pls_micom <- function(fit, R = 4999L, seed = NULL, ...) {
  .pls_check_fit(fit); if (fit$engine != "cSEM") .pls_abort("MICOM currently requires engine='cSEM'.")
  .pls_require("cSEM")
  if(!inherits(fit$backend,"cSEMResults_multi") || length(fit$backend)<2L) .pls_abort("MICOM requires at least two fitted groups; use cSEM with .id or grouped data.")
  if(!is.numeric(R)||length(R)!=1L||!is.finite(R)||R<2||R>.Machine$integer.max||R!=floor(R)) .pls_abort("R must be a positive integer of at least 2.")
  .pls_warn("MICOM requires separately assessed configural invariance and exchangeable independent units; small groups and multiple comparisons need caution.")
  cSEM::testMICOM(fit$backend, .R = as.integer(R), .seed = seed, ...)
}

#' Test multigroup differences using cSEM
#'
#' MGD compares structural parameters **between groups**, so it needs a model
#' estimated per group. cSEM produces the required `cSEMResults_multi` object
#' when it receives a *list* of data frames, which is what this function does;
#' passing a single fitted model makes cSEM answer "At least two groups
#' required". The signature mirrors [pls_mga()], which does the same split with
#' the native engine.
#'
#' @param model A `plssem_model` estimated once per group.
#' @param data Data frame containing the grouping column.
#' @param group Name of the column holding the group labels. At least two
#'   distinct levels are required.
#' @param ... Additional arguments passed to `cSEM::csem()` and
#'   `cSEM::testMGD()`.
#' @return Multigroup-difference result.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   pls_mgd(m, d, group = "system")
#' }
#' @export
pls_mgd <- function(model, data, group, ...) {
  if (inherits(model, "plssem_fit")) {
    .pls_abort(paste(
      "pls_mgd() takes the model, the data and the grouping column, not a fitted",
      "object: MGD re-estimates one model per group. Call",
      "pls_mgd(model, data, group = 'region'). For a native two-group comparison",
      "see pls_mga()."))
  }
  .pls_require("cSEM", "for multigroup difference testing.")
  .pls_validate_model(model)
  if (!is.character(group) || length(group) != 1L) {
    .pls_abort("group must be the name of a single column, for example group = 'region'.")
  }
  if (!group %in% names(data)) {
    .pls_abort(paste0("Column '", group, "' is not in the data. Available: ",
                      paste(names(data), collapse = ", "), "."))
  }
  levs <- unique(data[[group]])
  if (length(levs) < 2L) {
    .pls_abort(paste0("MGD needs at least two groups. Column '", group,
                      "' has a single level: ", as.character(levs[1]), "."))
  }
  por_grupo <- stats::setNames(
    lapply(levs, function(g) data[data[[group]] == g, , drop = FALSE]),
    as.character(levs)
  )
  res <- cSEM::csem(por_grupo, pls_syntax(model, dialect = "cSEM"), ...)
  cSEM::testMGD(res, ...)
}

#' Test endogeneity using the cSEM Hausman workflow
#'
#' The Hausman test needs an **instrumented** model, and cSEM takes the
#' instrument information at estimation time, not at test time. There is
#' therefore no argument to `pls_endogeneity()` that can supply instruments
#' after the fact; the fit must already contain them.
#'
#' @param fit A cSEM-backed fit estimated with an instrumented specification.
#' @param ... Passed to `cSEM::testHausman()`.
#' @return Backend test result.
#' @examples
#' \dontrun{
#' # Requires a cSEM fit estimated with instruments declared at estimation
#' # time; the pls_fit() specification DSL does not declare instruments, so
#' # no self-contained example can construct the required fit.
#' pls_endogeneity(fit_instrumented)
#' }
#' @export
pls_endogeneity <- function(fit, ...) {
  .pls_check_fit(fit); if (fit$engine != "cSEM") .pls_abort("Endogeneity testing currently requires engine='cSEM'.")
  res <- try(cSEM::testHausman(fit$backend, ...), silent = TRUE)
  if (inherits(res, "try-error") &&
      grepl("Instruments required", conditionMessage(attr(res, "condition")), fixed = TRUE)) {
    .pls_abort(paste(
      "The Hausman test needs an instrumented model, and cSEM records the",
      "instruments at estimation time, so no argument can add them here.",
      "Re-estimate with pls_fit(..., engine = 'cSEM') using an instrumented",
      "specification, then call pls_endogeneity() on that fit."))
  }
  res
}

#' Importance-performance map analysis using cSEM
#'
#' Adapter around `cSEM::doIPMA()` for a single-group cSEM-backed fit. Use
#' [pls_ipma_table()] to extract a publication table from the result.
#' @details Verify theoretical indicator scales and orientation before analysis. No automatic scaling or uncertainty; use [pls_ipma_table()] for a single-group point table.
#' @param fit A cSEM-backed fit.
#' @param ... Passed to `cSEM::doIPMA()`.
#' @return IPMA result.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   fit_csem <- pls_fit(m, d, engine = "cSEM")
#'   ipma <- pls_ipma(fit_csem)
#'   ipma
#' }
#' @export
pls_ipma <- function(fit, ...) {
  .pls_check_fit(fit); if (fit$engine != "cSEM") .pls_abort("IPMA currently requires engine='cSEM'.")
  .pls_require("cSEM")
  .pls_warn("IPMA requires theoretically comparable indicator scales and orientation; no automatic normalization or uncertainty is supplied.")
  cSEM::doIPMA(fit$backend, ...)
}

#' Nonlinear effects analysis using cSEM
#'
#' Adapter around `cSEM::doNonlinearEffectsAnalysis()` for a cSEM-backed fit
#' whose specification contains nonlinear (for example moderation) terms.
#' @param fit A cSEM-backed fit.
#' @param ... Passed to `cSEM::doNonlinearEffectsAnalysis()`.
#' @return Backend nonlinear-effects result.
#' @examples
#' if (requireNamespace("cSEM", quietly = TRUE)) {
#'   d <- pls_data("soil_crop")
#'   m <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#'   )
#'   m_nl <- pls_model(
#'     pls_measurement(
#'       pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'       pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'       pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'     ),
#'     pls_structural(pls_path("SOIL", "YIELD"), pls_path("NUTR", "YIELD"),
#'                    pls_moderation("SOIL", "NUTR", "YIELD",
#'                                   method = "two_stage"))
#'   )
#'   fit_nl <- pls_fit(m_nl, d, engine = "cSEM")
#'   pls_nonlinear_effects(fit_nl)
#' }
#' @export
pls_nonlinear_effects <- function(fit, ...) {
  .pls_check_fit(fit); if (fit$engine != "cSEM") .pls_abort("This nonlinear-effects analysis requires engine='cSEM'.")
  args <- list(...)
  if (!all(c(".dependent", ".independent", ".moderator") %in% names(args))) {
    mods <- Filter(function(x) x$type == "moderation", fit$model$structural$relations)
    if (!length(mods)) .pls_abort("No moderation relation in the model; supply .dependent, .independent and .moderator via ....")
    if (is.null(args$.dependent)) args$.dependent <- mods[[1]]$outcome
    if (is.null(args$.independent)) args$.independent <- mods[[1]]$predictor
    if (is.null(args$.moderator)) args$.moderator <- mods[[1]]$moderator
  }
  do.call(cSEM::doNonlinearEffectsAnalysis, c(list(fit$backend), args))
}
