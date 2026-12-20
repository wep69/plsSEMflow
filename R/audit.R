# Auditing -----------------------------------------------------------------

.pls_audit_text <- function(x, arg) {
  if (is.null(x)) return(NULL)
  if (!is.character(x) || !length(x) || anyNA(x) || !any(nzchar(trimws(x))))
    .pls_abort(paste0(arg, " must be a non-empty character string when supplied."))
  paste(x, collapse = " ")
}

.pls_audit_describe <- function(z) {
  if (is.character(z)) return(paste(z, collapse = " "))
  paste0("supplied result object of class ", paste(class(z), collapse = "/"))
}

#' Audit a PLS-SEM specification or fitted model
#'
#' Runs automated specification and data checks (indicator counts, missing
#' data, sample size flags) and, for a native fit, estimation diagnostics
#' (convergence, loadings, reliability, HTMT and VIF), returning issues,
#' warnings and contextual notes. The audit flags points for judgement; it
#' does not delete indicators or certify the model.
#'
#' The returned `$checklist` is a reviewer reporting checklist. Each item is
#' `reported` (evidence supplied), `attention` (evidence supplied but a flag
#' or a missing companion piece needs judgement), `not_assessed` (no evidence
#' supplied; never read as approval), or `not_applicable`. Items can be fed
#' with the result objects of [pls_cta()], [pls_fit_test()], [pls_cmb()],
#' [pls_missing()], [pls_predict()], [pls_cvpat()] or [pls_model_select()],
#' [pls_nca()] and [pls_cipma()], plus an HTMT bootstrap result and a
#' bootstrap object. Nothing is re-estimated: evidence numbers are copied
#' from the supplied objects.
#' @param x A `plssem_model` or `plssem_fit`.
#' @param data Optional data when auditing a specification.
#' @param representation Declared construct representation: `"composite"`,
#'   `"common_factor"`, a single value for all constructs, or a named vector
#'   per construct. Reflective Mode A in the native engine is still a
#'   composite representation; a common-factor claim needs a consistent
#'   estimator (for example PLSc through a backend).
#' @param mode_justification Theoretical justification of the measurement
#'   mode, used when no `cta` result is supplied.
#' @param fit_rationale Explicit rationale for omitting an overall fit test,
#'   used when no `fit_test` result is supplied.
#' @param ipma_reported Logical: is an IPMA reported for this model? When
#'   `TRUE`, the checklist asks for necessity (cIPMA/NCA) evidence.
#' @param boot Optional bootstrap object from the same fit; defaults to a
#'   bootstrap attached to the fit.
#' @param htmt Optional HTMT bootstrap result: the list returned by
#'   [pls_measurement_interpret()] with `R > 0`, or a data frame with
#'   `conf_low`/`conf_high` columns (for example a publication table).
#' @param cta Optional [pls_cta()] result.
#' @param fit_test Optional [pls_fit_test()] result.
#' @param cmb Optional [pls_cmb()] result.
#' @param missing Optional [pls_missing()] result.
#' @param prediction Optional [pls_predict()] result. Note what the package
#'   computes: construct-score cross-validation against a linear-model
#'   benchmark, not indicator-level PLSpredict.
#' @param cvpat Optional CVPAT evidence: a [pls_model_select()] result with
#'   a `cvpat_csem` criterion, a data frame with `statistic`/`p_value`, or a
#'   backend CVPAT result from [pls_cvpat()]. Native score loss is not CVPAT.
#' @param nca Optional [pls_nca()] result.
#' @param cipma Optional [pls_cipma()] result.
#' @param robustness Optional named list with any of `nonnormality`,
#'   `endogeneity`, `heterogeneity`, `nonlinearity` and
#'   `heteroskedasticity`; each element is a character summary or a result
#'   object (for example from [pls_heterogeneity()], [pls_nonlinear_test()]
#'   or [pls_endogeneity()]).
#' @param method_sensitivity Optional character summary (or list) of
#'   method-choice sensitivity checks: estimator, weighting scheme,
#'   bootstrap type/seed and software versions are recorded automatically
#'   in `$settings`, but sensitivity itself is only `reported` when this
#'   summary is supplied.
#' @param lang Language of the checklist labels, evidence and actions.
#' @return A structured audit with issues, warnings, contextual notes, a
#'   reviewer `$checklist` data frame and recorded `$settings`.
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
#' pls_audit(m, data = d)
#' fit <- pls_fit(m, d, engine = "native")
#' aud <- pls_audit(fit)
#' aud$checklist[, c("item", "status")]
#' # Feed the checklist with diagnostic objects (small R for illustration):
#' cta <- pls_cta(fit, R = 99L, seed = 1L)
#' ft <- pls_fit_test(fit, R = 29L, seed = 1L)
#' aud2 <- pls_audit(fit, representation = "composite", cta = cta,
#'                   fit_test = ft, lang = "pt")
#' aud2$checklist[aud2$checklist$item %in%
#'   c("construct_representation", "measurement_mode_cta",
#'     "overall_fit_test"), c("item", "status", "evidence")]
#' @export
pls_audit <- function(x, data = NULL, representation = NULL,
                      mode_justification = NULL, fit_rationale = NULL,
                      ipma_reported = FALSE, boot = NULL, htmt = NULL,
                      cta = NULL, fit_test = NULL, cmb = NULL,
                      missing = NULL, prediction = NULL, cvpat = NULL,
                      nca = NULL, cipma = NULL, robustness = NULL,
                      method_sensitivity = NULL, lang = c("en", "pt")) {
  lang <- match.arg(lang)
  tr <- function(en, pt) if (lang == "pt") pt else en
  model <- if (inherits(x, "plssem_fit")) x$model else x
  if (!inherits(model, "plssem_model")) .pls_abort("x must be a plssem_model or plssem_fit.")
  if (is.null(data) && inherits(x, "plssem_fit")) data <- x$data
  if (!is.logical(ipma_reported) || length(ipma_reported) != 1L || is.na(ipma_reported))
    .pls_abort("ipma_reported must be TRUE or FALSE.")
  mode_justification <- .pls_audit_text(mode_justification, "mode_justification")
  fit_rationale <- .pls_audit_text(fit_rationale, "fit_rationale")
  check_class <- function(z, cls, arg, fn) {
    if (!is.null(z) && !inherits(z, cls))
      .pls_abort(paste0(arg, " must be a ", fn, " result (class ", cls, ") when supplied."))
  }
  check_class(cta, "plssem_cta", "cta", "pls_cta()")
  check_class(fit_test, "plssem_fit_test", "fit_test", "pls_fit_test()")
  check_class(cmb, "plssem_cmb", "cmb", "pls_cmb()")
  check_class(missing, "plssem_missing", "missing", "pls_missing()")
  check_class(prediction, "plssem_prediction", "prediction", "pls_predict()")
  check_class(nca, "plssem_nca", "nca", "pls_nca()")
  check_class(cipma, "plssem_cipma", "cipma", "pls_cipma()")
  if (is.null(boot) && inherits(x, "plssem_fit")) boot <- x$bootstrap
  if (!is.null(boot) && !inherits(boot, "plssem_bootstrap"))
    .pls_abort("boot must be a pls_bootstrap() result when supplied.")
  robust_names <- c("nonnormality", "endogeneity", "heterogeneity",
                    "nonlinearity", "heteroskedasticity")
  if (!is.null(robustness)) {
    if (!is.list(robustness) || is.null(names(robustness)) ||
        !all(names(robustness) %in% robust_names))
      .pls_abort(paste0("robustness must be a named list with elements among: ",
                        paste(robust_names, collapse = ", "), "."))
  }
  issues <- character(); warnings <- character(); notes <- character()
  .pls_validate_model(model, data)
  cs <- model$measurement$constructs
  cnames <- vapply(cs, `[[`, character(1), "name")
  for (cst in cs) {
    if (cst$type == "reflective" && length(cst$indicators) < 2) warnings <- c(warnings, paste0(cst$name, ": reflective construct has fewer than two indicators."))
    if (cst$type %in% c("composite", "formative") && length(cst$indicators) < 2) notes <- c(notes, paste0(cst$name, ": single-indicator composite; justify its interpretation."))
  }
  miss_pct <- NULL
  if (!is.null(data)) {
    man <- .pls_manifest_names(model); n <- nrow(data)
    n_complete <- sum(stats::complete.cases(data[, man, drop = FALSE]))
    notes <- c(notes, paste0("Input rows: ", n, "; complete manifest rows: ", n_complete,
                             ". Independent experimental units may be fewer; specify the sampling design."))
    if (n_complete < 100) notes <- c(notes, "Fewer than 100 complete manifest rows is a descriptive flag, not a universal minimum. Evaluate prospective effect sizes, power, reliability, complexity and dependence; see pls_sample_size() and model-specific simulation.")
    miss <- colMeans(is.na(data[, man, drop = FALSE])); miss_pct <- 100 * miss
    if (any(miss > 0)) warnings <- c(warnings, paste0("Missing data present in ", sum(miss > 0), " manifest variables; define the missing-data strategy before final inference."))
  }
  htmt_point_max <- NA_real_
  if (inherits(x, "plssem_fit") && x$engine == "native") {
    ma <- pls_measurement_assess(x); sa <- pls_structural_assess(x)
    if (!is.null(ma$htmt)) {
      hv <- ma$htmt[upper.tri(ma$htmt)]; hv <- hv[is.finite(hv)]
      if (length(hv)) htmt_point_max <- max(hv)
    }
    if (!isTRUE(x$native$converged)) issues <- c(issues, "Native estimation did not converge; do not interpret provisional results as final.")
    prep <- x$native$preprocessing
    if (length(prep$rows_omitted)) warnings <- c(warnings, paste0(length(prep$rows_omitted), " rows omitted by complete-case analysis; selection bias is possible."))
    low <- ma$loadings[which(is.finite(ma$loadings$loading) & abs(ma$loadings$loading) < 0.70), , drop = FALSE]
    if (any(!is.finite(ma$loadings$loading))) issues <- c(issues, "Undefined indicator loadings detected.")
    for (cst in Filter(function(z) z$type == "reflective", cs)) {
      ld <- ma$loadings$loading[ma$loadings$construct == cst$name]
      if (any(ld < 0, na.rm = TRUE) && any(ld > 0, na.rm = TRUE)) warnings <- c(warnings, paste0(cst$name, ": mixed loading signs; verify indicator orientation and coding before interpreting reliability."))
    }
    if (nrow(ma$reliability) && anyNA(ma$reliability[c("alpha", "rhoC", "AVE")])) notes <- c(notes, "Some reliability or AVE diagnostics are undefined; single-indicator measures do not identify internal consistency.")
    if (!is.null(ma$htmt) && anyNA(ma$htmt[upper.tri(ma$htmt)])) warnings <- c(warnings, "Some HTMT pairs are undefined; do not treat missing results as evidence of discriminant validity.")
    if (any(is.infinite(c(ma$formative_vif$VIF, sa$vif$VIF)))) issues <- c(issues, "Infinite diagnostic VIF indicates numerical collinearity.")
    if (anyNA(c(ma$formative_vif$VIF, sa$vif$VIF))) warnings <- c(warnings, "Some VIF values are undefined.")
    if (anyNA(sa$f2$f2)) notes <- c(notes, "Some fixed-score f2 values are undefined; inspect residual variance and model rank.")
    if (nrow(low)) notes <- c(notes, paste0(nrow(low), " loading(s) below |0.70|. Do not delete indicators automatically; inspect content validity, reliability, AVE and theoretical coverage."))
    if (nrow(ma$reliability) && any(ma$reliability$AVE < 0.50, na.rm = TRUE)) warnings <- c(warnings, "At least one reflective construct has AVE below 0.50.")
    if (!is.null(ma$htmt) && any(ma$htmt[upper.tri(ma$htmt)] > 0.90, na.rm = TRUE)) warnings <- c(warnings, "At least one HTMT value exceeds 0.90; inspect discriminant validity and bootstrap HTMT when available.")
    if (any(ma$formative_vif$VIF > 5, na.rm = TRUE)) warnings <- c(warnings, "Measurement block VIF above 5 detected.")
    if (any(sa$vif$VIF > 5, na.rm = TRUE)) warnings <- c(warnings, "Structural predictor VIF above 5 detected.")
    if (is.null(boot)) notes <- c(notes, "No bootstrap object is attached. Final coefficient reporting should include user-selected resampling uncertainty when inferential claims are made.")
  }

  ## ---- reviewer checklist -------------------------------------------------
  rows <- list()
  add <- function(item, label_en, label_pt, status, evidence, action) {
    rows[[length(rows) + 1L]] <<- data.frame(
      item = item, label = tr(label_en, label_pt), status = status,
      evidence = evidence, action = action, stringsAsFactors = FALSE)
  }
  declared <- paste(vapply(cs, function(z) paste0(z$name, "=", z$type, "/Mode ", z$mode),
                           character(1)), collapse = ", ")
  engine <- if (inherits(x, "plssem_fit")) x$engine else NA_character_
  estimator <- if (inherits(x, "plssem_fit")) x$estimator else NA_character_
  scheme <- if (inherits(x, "plssem_fit") && identical(x$engine, "native"))
    x$native$settings$scheme else NA_character_

  ## 1. construct representation
  rep_norm <- NULL
  if (!is.null(representation)) {
    if (!is.character(representation) || !length(representation) || anyNA(representation))
      .pls_abort("representation must be \"composite\" or \"common_factor\" (single value or named per construct).")
    vals <- tolower(gsub("[ -]+", "_", trimws(representation)))
    if (!all(vals %in% c("composite", "common_factor")))
      .pls_abort("representation values must be \"composite\" or \"common_factor\".")
    if (!is.null(names(representation))) {
      if (!all(names(representation) %in% cnames) || anyDuplicated(names(representation)))
        .pls_abort("Named representation must use construct names of the model, without duplicates.")
      rep_norm <- stats::setNames(vals, names(representation))
    } else {
      if (length(vals) != 1L)
        .pls_abort("Unnamed representation must be a single value; name it per construct otherwise.")
      rep_norm <- stats::setNames(rep(vals, length(cnames)), cnames)
    }
  }
  if (is.null(rep_norm)) {
    add("construct_representation", "Construct representation declared (composite vs common factor)",
        "Representa\u00e7\u00e3o do construto declarada (comp\u00f3sito vs fator comum)", "not_assessed",
        tr(paste0("Model declares ", declared, "; no explicit representation declaration supplied.",
                  if (!is.na(engine)) paste0(" Engine: ", engine, ", estimator: ", estimator, ".") else ""),
           paste0("O modelo declara ", declared, "; nenhuma declara\u00e7\u00e3o expl\u00edcita de representa\u00e7\u00e3o foi fornecida.",
                  if (!is.na(engine)) paste0(" Motor: ", engine, ", estimador: ", estimator, ".") else "")),
        tr("Declare composite vs common factor per construct (representation=). Native PLS-PM estimates composites even for reflective Mode A blocks; a common-factor claim needs a consistent estimator such as PLSc.",
           "Declare comp\u00f3sito vs fator comum por construto (representation=). O PLS-PM nativo estima comp\u00f3sitos mesmo em blocos reflexivos Mode A; afirmar fator comum exige estimador consistente, como PLSc."))
  } else {
    missing_rep <- setdiff(cnames, names(rep_norm))
    mismatch <- inherits(x, "plssem_fit") && identical(x$engine, "native") &&
      any(rep_norm == "common_factor")
    status <- if (length(missing_rep) || mismatch) "attention" else "reported"
    add("construct_representation", "Construct representation declared (composite vs common factor)",
        "Representa\u00e7\u00e3o do construto declarada (comp\u00f3sito vs fator comum)", status,
        paste0(paste(paste0(names(rep_norm), "=", rep_norm), collapse = ", "),
               if (length(missing_rep)) paste0("; ", tr("undeclared: ", "sem declara\u00e7\u00e3o: "),
                                                paste(missing_rep, collapse = ", ")) else "",
               if (mismatch) tr("; native engine estimates composites, so a common-factor declaration is not matched by this fit",
                                 "; o motor nativo estima comp\u00f3sitos, logo a declara\u00e7\u00e3o de fator comum n\u00e3o corresponde a este ajuste") else ""),
        tr("Keep the declaration next to the construct definitions; match estimator to representation.",
           "Mantenha a declara\u00e7\u00e3o junto \u00e0s defini\u00e7\u00f5es dos construtos; combine estimador e representa\u00e7\u00e3o."))
  }

  ## 2. CTA or theoretical justification
  if (!is.null(cta)) {
    tb <- cta$table
    verdicts <- paste(paste0(tb$construct, "=", tb$verdict), collapse = ", ")
    status <- if (any(tb$verdict != "reflective_consistent")) "attention" else "reported"
    add("measurement_mode_cta", "Measurement mode: CTA or theoretical justification",
        "Modo de mensura\u00e7\u00e3o: CTA ou justificativa te\u00f3rica", status,
        paste0("pls_cta: ", verdicts, " (R=", cta$settings$R,
               ", correction=", cta$settings$correction, ")"),
        tr("Non-rejection does not prove reflective measurement; keep the theoretical justification in the text.",
           "N\u00e3o rejeitar n\u00e3o prova mensura\u00e7\u00e3o reflexiva; mantenha a justificativa te\u00f3rica no texto."))
  } else if (!is.null(mode_justification)) {
    add("measurement_mode_cta", "Measurement mode: CTA or theoretical justification",
        "Modo de mensura\u00e7\u00e3o: CTA ou justificativa te\u00f3rica", "reported",
        paste0(tr("Theoretical justification supplied: ", "Justificativa te\u00f3rica fornecida: "),
               mode_justification),
        tr("Optionally add pls_cta() evidence; theory comes first either way.",
           "Opcionalmente acrescente evid\u00eancia de pls_cta(); a teoria vem primeiro de qualquer forma."))
  } else {
    add("measurement_mode_cta", "Measurement mode: CTA or theoretical justification",
        "Modo de mensura\u00e7\u00e3o: CTA ou justificativa te\u00f3rica", "not_assessed",
        tr("No pls_cta() result and no theoretical justification supplied.",
           "Nenhum resultado de pls_cta() nem justificativa te\u00f3rica fornecidos."),
        tr("Run pls_cta() and/or supply mode_justification=; do not choose the mode from correlations alone.",
           "Execute pls_cta() e/ou forne\u00e7a mode_justification=; n\u00e3o escolha o modo s\u00f3 pelas correla\u00e7\u00f5es."))
  }

  ## 3. HTMT with bootstrap CI
  htmt_tab <- NULL
  if (!is.null(htmt)) {
    htmt_tab <- if (is.data.frame(htmt)) htmt else htmt$htmt_intervals
    if (!is.data.frame(htmt_tab) || !all(c("conf_low", "conf_high") %in% names(htmt_tab)))
      .pls_abort("htmt must be a pls_measurement_interpret() result or a data frame with conf_low/conf_high columns.")
    if ("metric" %in% names(htmt_tab)) htmt_tab <- htmt_tab[htmt_tab$metric == "HTMT", , drop = FALSE]
  }
  if (!is.null(htmt_tab) && nrow(htmt_tab) && any(is.finite(htmt_tab$conf_high))) {
    r_htmt <- if ("R" %in% names(htmt_tab)) max(htmt_tab$R, na.rm = TRUE) else NA
    add("htmt_bootstrap_ci", "HTMT with bootstrap confidence interval",
        "HTMT com intervalo de confian\u00e7a bootstrap", "reported",
        sprintf(tr("HTMT bootstrap CI supplied for %d pair(s), R=%s, largest upper limit %.3f.",
                   "IC bootstrap de HTMT fornecido para %d par(es), R=%s, maior limite superior %.3f."),
                nrow(htmt_tab), ifelse(is.finite(r_htmt), r_htmt, "not recorded"),
                max(htmt_tab$conf_high, na.rm = TRUE)),
        tr("Report HTMT with its interval, not Fornell-Larcker alone.",
           "Relate o HTMT com seu intervalo, n\u00e3o apenas Fornell-Larcker."))
  } else {
    add("htmt_bootstrap_ci", "HTMT with bootstrap confidence interval",
        "HTMT com intervalo de confian\u00e7a bootstrap", "not_assessed",
        if (is.finite(htmt_point_max))
          sprintf(tr("Point HTMT only (largest %.3f); no bootstrap interval supplied.",
                     "Apenas HTMT pontual (maior %.3f); nenhum intervalo bootstrap fornecido."),
                  htmt_point_max)
        else tr("No HTMT bootstrap interval supplied.",
                "Nenhum intervalo bootstrap de HTMT fornecido."),
        tr("Supply htmt=pls_measurement_interpret(fit, R=...) with R > 0, or an HTMT publication table with intervals.",
           "Forne\u00e7a htmt=pls_measurement_interpret(fit, R=...) com R > 0, ou tabela de publica\u00e7\u00e3o de HTMT com intervalos."))
  }

  ## 4. overall fit test or rationale
  if (!is.null(fit_test)) {
    tb <- fit_test$table
    dec <- paste(paste0(tb$model, "/", tb$measure, "=", tb$decision_95), collapse = ", ")
    status <- if (any(tb$decision_95 == "reject")) "attention" else "reported"
    add("overall_fit_test", "Overall fit test (HI95/HI99) or rationale for omitting it",
        "Teste de ajuste global (HI95/HI99) ou justificativa da omiss\u00e3o", status,
        paste0("pls_fit_test (", fit_test$settings$engine, ", R=", fit_test$settings$R,
               "): ", dec),
        tr("Report SRMR/dULS/dG against HI95/HI99 for estimated and saturated models; never an isolated SRMR < 0.08 verdict.",
           "Relate SRMR/dULS/dG contra HI95/HI99 nos modelos estimado e saturado; nunca um veredito isolado de SRMR < 0,08."))
  } else if (!is.null(fit_rationale)) {
    add("overall_fit_test", "Overall fit test (HI95/HI99) or rationale for omitting it",
        "Teste de ajuste global (HI95/HI99) ou justificativa da omiss\u00e3o", "reported",
        paste0(tr("Omission rationale supplied: ", "Justificativa da omiss\u00e3o fornecida: "),
               fit_rationale),
        tr("Optionally add pls_fit_test() evidence.",
           "Opcionalmente acrescente evid\u00eancia de pls_fit_test()."))
  } else {
    add("overall_fit_test", "Overall fit test (HI95/HI99) or rationale for omitting it",
        "Teste de ajuste global (HI95/HI99) ou justificativa da omiss\u00e3o", "not_assessed",
        tr("No pls_fit_test() result and no omission rationale supplied.",
           "Nenhum resultado de pls_fit_test() nem justificativa de omiss\u00e3o fornecidos."),
        tr("Run pls_fit_test() or supply fit_rationale=.",
           "Execute pls_fit_test() ou forne\u00e7a fit_rationale=."))
  }

  ## 5. predictive assessment: prediction + CVPAT jointly, labelled as-is
  cvpat_ev <- NULL
  if (!is.null(cvpat)) {
    if (inherits(cvpat, "plssem_model_select")) {
      if (is.null(cvpat$cvpat))
        .pls_abort("cvpat model-selection result has no CVPAT component; add \"cvpat_csem\" to criteria in pls_model_select() (native score loss is not CVPAT).")
      cv <- cvpat$cvpat
      cvpat_ev <- sprintf("CVPAT via cSEM (pls_model_select cvpat_csem): statistic=%.3f, p=%.3f, favoured=%s",
                          cv$statistic[1], cv$p_value[1], cv$favoured[1])
    } else if (is.data.frame(cvpat) && all(c("statistic", "p_value") %in% names(cvpat))) {
      cvpat_ev <- sprintf("CVPAT supplied: statistic=%.3f, p=%.3f",
                          cvpat$statistic[1], cvpat$p_value[1])
    } else {
      cvpat_ev <- paste0(tr("CVPAT backend result supplied (", "Resultado CVPAT de backend fornecido ("),
                         paste(class(cvpat), collapse = "/"), ")")
    }
  }
  pred_ev <- NULL
  if (!is.null(prediction)) {
    pred_ev <- sprintf(
      tr("pls_predict construct-score cross-validation (folds=%s, repeats=%s; not indicator-level PLSpredict)",
         "valida\u00e7\u00e3o cruzada de escores de construto de pls_predict (folds=%s, repeats=%s; n\u00e3o \u00e9 PLSpredict de indicadores)"),
      prediction$settings$folds, prediction$settings$repeats)
  }
  pred_label_en <- "Predictive assessment: prediction and CVPAT jointly"
  pred_label_pt <- "Avalia\u00e7\u00e3o preditiva: predi\u00e7\u00e3o e CVPAT conjuntamente"
  if (!is.null(pred_ev) && !is.null(cvpat_ev)) {
    add("predictive_assessment", pred_label_en, pred_label_pt, "reported",
        paste(pred_ev, cvpat_ev, sep = "; "),
        tr("Read CVPAT first for the model comparison and prediction diagnostics per construct; label score-level and indicator-level losses as what they are.",
           "Leia primeiro o CVPAT para comparar modelos e os diagn\u00f3sticos de predi\u00e7\u00e3o por construto; rotule perdas de escore e de indicador como o que s\u00e3o."))
  } else if (!is.null(pred_ev) || !is.null(cvpat_ev)) {
    add("predictive_assessment", pred_label_en, pred_label_pt, "attention",
        paste0(if (!is.null(pred_ev)) pred_ev else cvpat_ev, "; ",
               if (is.null(cvpat_ev))
                 tr("no CVPAT evidence supplied (pls_cvpat() via cSEM, or pls_model_select() with cvpat_csem; native score loss is not CVPAT)",
                    "nenhuma evid\u00eancia de CVPAT fornecida (pls_cvpat() via cSEM, ou pls_model_select() com cvpat_csem; perda de escore nativa n\u00e3o \u00e9 CVPAT)")
               else tr("no prediction diagnostics supplied (pls_predict() is construct-score cross-validation, not indicator-level PLSpredict)",
                       "nenhum diagn\u00f3stico de predi\u00e7\u00e3o fornecido (pls_predict() \u00e9 valida\u00e7\u00e3o cruzada de escores, n\u00e3o PLSpredict de indicadores)")),
        tr("Supply prediction= and cvpat= jointly when predictive claims are made.",
           "Forne\u00e7a prediction= e cvpat= conjuntamente quando houver afirma\u00e7\u00f5es preditivas."))
  } else {
    add("predictive_assessment", pred_label_en, pred_label_pt, "not_assessed",
        tr("No prediction or CVPAT evidence supplied.",
           "Nenhuma evid\u00eancia de predi\u00e7\u00e3o ou CVPAT fornecida."),
        tr("When prediction is claimed, supply prediction=pls_predict(...) and cvpat= jointly; pls_predict() is construct-score cross-validation (not indicator PLSpredict) and pls_cvpat() is the cSEM indicator-level test.",
           "Quando houver afirma\u00e7\u00e3o preditiva, forne\u00e7a prediction=pls_predict(...) e cvpat= conjuntamente; pls_predict() \u00e9 valida\u00e7\u00e3o cruzada de escores (n\u00e3o PLSpredict de indicadores) e pls_cvpat() \u00e9 o teste de indicadores via cSEM."))
  }

  ## 6. robustness block
  robust_labels <- list(
    nonnormality = c("Robustness: nonnormality", "Robustez: n\u00e3o-normalidade"),
    endogeneity = c("Robustness: endogeneity", "Robustez: endogeneidade"),
    heterogeneity = c("Robustness: heterogeneity", "Robustez: heterogeneidade"),
    nonlinearity = c("Robustness: nonlinearity", "Robustez: n\u00e3o-linearidade"),
    heteroskedasticity = c("Robustness: heteroskedasticity", "Robustez: heterocedasticidade"))
  robust_actions <- list(
    nonnormality = c("Summarise indicator skew/kurtosis and state how inference handles it (bootstrap does not remove bias from severe nonnormality); supply robustness=list(nonnormality=...).",
                     "Resuma assimetria/curtose dos indicadores e declare como a infer\u00eancia lida com isso (bootstrap n\u00e3o remove vi\u00e9s de n\u00e3o-normalidade severa); forne\u00e7a robustness=list(nonnormality=...)."),
    endogeneity = c("State the identification argument; pls_endogeneity() is a cSEM Hausman route needing instruments declared at estimation, and no native copula/IV estimator is implemented. Supply robustness=list(endogeneity=...).",
                    "Declare o argumento de identifica\u00e7\u00e3o; pls_endogeneity() \u00e9 a rota Hausman via cSEM e exige instrumentos declarados na estima\u00e7\u00e3o, e n\u00e3o h\u00e1 estimador nativo de c\u00f3pula/IV. Forne\u00e7a robustness=list(endogeneity=...)."),
    heterogeneity = c("Check unobserved heterogeneity / group differences (pls_heterogeneity(), pls_mga() with invariance) or justify homogeneity; supply robustness=list(heterogeneity=...).",
                      "Verifique heterogeneidade n\u00e3o observada / diferen\u00e7as entre grupos (pls_heterogeneity(), pls_mga() com invari\u00e2ncia) ou justifique homogeneidade; forne\u00e7a robustness=list(heterogeneity=...)."),
    nonlinearity = c("Check quadratic/nonlinear terms (pls_nonlinear_test(), pls_quadratic()) or justify linearity; supply robustness=list(nonlinearity=...).",
                     "Verifique termos quadr\u00e1ticos/n\u00e3o-lineares (pls_nonlinear_test(), pls_quadratic()) ou justifique linearidade; forne\u00e7a robustness=list(nonlinearity=...)."),
    heteroskedasticity = c("Inspect structural residual spread (score-regression diagnostics as sensitivity, not proof) and state the resampling unit; supply robustness=list(heteroskedasticity=...).",
                           "Examine a dispers\u00e3o dos res\u00edduos estruturais (diagn\u00f3sticos de regress\u00e3o de escores como sensibilidade, n\u00e3o prova) e declare a unidade de reamostragem; forne\u00e7a robustness=list(heteroskedasticity=...)."))
  rel_types <- vapply(model$structural$relations, `[[`, character(1), "type")
  for (nm in robust_names) {
    z <- if (!is.null(robustness)) robustness[[nm]] else NULL
    lab <- robust_labels[[nm]]; act <- robust_actions[[nm]]
    if (!is.null(z)) {
      add(paste0("robustness_", nm), lab[1], lab[2], "reported",
          .pls_audit_describe(z), tr(act[1], act[2]))
    } else {
      extra <- ""
      if (nm == "nonlinearity" && any(rel_types %in% c("quadratic", "nonlinear")))
        extra <- tr(" Model declares quadratic/nonlinear relation(s), but no result was supplied.",
                    " O modelo declara rela\u00e7\u00e3o(\u00f5es) quadr\u00e1tica(s)/n\u00e3o-linear(es), mas nenhum resultado foi fornecido.")
      add(paste0("robustness_", nm), lab[1], lab[2], "not_assessed",
          paste0(tr("No evidence supplied.", "Nenhuma evid\u00eancia fornecida."), extra),
          tr(act[1], act[2]))
    }
  }

  ## 7. common method bias
  if (!is.null(cmb)) {
    tb <- cmb$table
    flagged <- sum(!tb$within_threshold)
    has_marker <- !is.null(cmb$marker_table) && nrow(cmb$marker_table) > 0
    status <- if (flagged > 0) "attention" else "reported"
    add("common_method_bias", "Common method bias screen (full-collinearity VIF / marker)",
        "Triagem de vi\u00e9s de m\u00e9todo comum (VIF de colinearidade total / marcador)", status,
        sprintf(tr("pls_cmb: %d of %d construct VIF(s) above %.1f (largest %.2f); marker %s.",
                   "pls_cmb: %d de %d VIF(s) de construto acima de %.1f (maior %.2f); marcador %s."),
                flagged, nrow(tb), cmb$settings$threshold, max(tb$vif),
                if (has_marker) tr("supplied", "fornecido") else tr("not supplied", "n\u00e3o fornecido")),
        tr("The VIF screen and marker are diagnostics, not proof of absence of CMB; Harman/ULMC are not implemented as proof.",
           "A triagem por VIF e o marcador s\u00e3o diagn\u00f3sticos, n\u00e3o prova de aus\u00eancia de CMB; Harman/ULMC n\u00e3o s\u00e3o implementados como prova."))
  } else {
    add("common_method_bias", "Common method bias screen (full-collinearity VIF / marker)",
        "Triagem de vi\u00e9s de m\u00e9todo comum (VIF de colinearidade total / marcador)", "not_assessed",
        tr("No pls_cmb() result supplied.", "Nenhum resultado de pls_cmb() fornecido."),
        tr("Run pls_cmb() (marker= when a measured marker exists) or justify why CMB is not a concern by design.",
           "Execute pls_cmb() (marker= quando houver marcador medido) ou justifique por que CMB n\u00e3o preocupa pelo desenho."))
  }

  ## 8. missing data
  if (!is.null(missing)) {
    mech <- missing$mechanism
    status <- if (identical(missing$method, "audit") &&
                  !identical(mech$verdict, "no_missing")) "attention" else "reported"
    add("missing_data", "Missing data: mechanism, percentage and method",
        "Dados faltantes: mecanismo, percentual e m\u00e9todo", status,
        sprintf(tr("pls_missing method=%s; mechanism verdict=%s; largest indicator missing %.1f%%; incomplete cases %.1f%%.",
                   "pls_missing m\u00e9todo=%s; veredito do mecanismo=%s; maior percentual faltante por indicador %.1f%%; casos incompletos %.1f%%."),
                missing$method, mech$verdict, mech$max_pct_missing,
                mech$pct_cases_incomplete),
        tr("Mechanism verdicts are diagnostics: rejecting MCAR does not distinguish MAR from MNAR. Report method and pooling rule with the estimates.",
           "Vereditos de mecanismo s\u00e3o diagn\u00f3sticos: rejeitar MCAR n\u00e3o distingue MAR de MNAR. Relate m\u00e9todo e regra de pooling junto \u00e0s estimativas."))
  } else if (!is.null(miss_pct) && !any(miss_pct > 0)) {
    add("missing_data", "Missing data: mechanism, percentage and method",
        "Dados faltantes: mecanismo, percentual e m\u00e9todo", "reported",
        tr("No missing values in the manifest indicators of the supplied data (0%).",
           "Sem valores faltantes nos indicadores manifestos dos dados fornecidos (0%)."),
        tr("State the complete-data basis and the analysis rows.",
           "Declare a base de dados completos e as linhas de an\u00e1lise."))
  } else {
    add("missing_data", "Missing data: mechanism, percentage and method",
        "Dados faltantes: mecanismo, percentual e m\u00e9todo", "not_assessed",
        if (!is.null(miss_pct))
          sprintf(tr("Missing values present (largest indicator %.1f%%) but no pls_missing() result supplied.",
                     "Valores faltantes presentes (maior indicador %.1f%%), mas nenhum resultado de pls_missing() fornecido."),
                  max(miss_pct))
        else tr("No data or pls_missing() result supplied.",
                "Nenhum dado ou resultado de pls_missing() fornecido."),
        tr("Run pls_missing() (audit first, then a declared treatment) and supply missing=; report mechanism diagnostics, percentages and method.",
           "Execute pls_missing() (auditoria primeiro, depois tratamento declarado) e forne\u00e7a missing=; relate diagn\u00f3sticos de mecanismo, percentuais e m\u00e9todo."))
  }

  ## 9. necessity when IPMA is reported
  if (!is.null(cipma)) {
    tb <- cipma$table
    add("necessity_cipma", "Necessity (cIPMA) when IPMA is reported",
        "Necessidade (cIPMA) quando IPMA \u00e9 relatado", "reported",
        sprintf(tr("pls_cipma for target %s: %d predictor(s), %d necessary, priorities: %s.",
                   "pls_cipma para o alvo %s: %d preditor(es), %d necess\u00e1rio(s), prioridades: %s."),
                cipma$settings$target, nrow(tb), sum(tb$necessary),
                paste(paste0(tb$predictor, "=", tb$priority), collapse = ", ")),
        tr("Report must-have (necessity) next to should-have (importance/performance); necessity is not sufficiency or causality.",
           "Relate must-have (necessidade) junto a should-have (import\u00e2ncia/performance); necessidade n\u00e3o \u00e9 sufici\u00eancia nem causalidade."))
  } else if (!is.null(nca)) {
    tb <- nca$table
    status <- if (ipma_reported) "attention" else "reported"
    add("necessity_cipma", "Necessity (cIPMA) when IPMA is reported",
        "Necessidade (cIPMA) quando IPMA \u00e9 relatado", status,
        sprintf(tr("pls_nca for target %s: %d predictor/ceiling row(s), %d necessary%s.",
                   "pls_nca para o alvo %s: %d linha(s) preditor/teto, %d necess\u00e1ria(s)%s."),
                nca$settings$target, nrow(tb), sum(tb$necessary),
                if (ipma_reported) tr("; IPMA reported without the combined cIPMA classification",
                                       "; IPMA relatado sem a classifica\u00e7\u00e3o combinada do cIPMA") else ""),
        tr("When IPMA is reported, prefer pls_cipma() so necessity and importance/performance share declared bounds.",
           "Quando IPMA \u00e9 relatado, prefira pls_cipma() para necessidade e import\u00e2ncia/performance compartilharem limites declarados."))
  } else if (ipma_reported) {
    add("necessity_cipma", "Necessity (cIPMA) when IPMA is reported",
        "Necessidade (cIPMA) quando IPMA \u00e9 relatado", "not_assessed",
        tr("IPMA is reported but no pls_cipma()/pls_nca() necessity evidence supplied.",
           "IPMA \u00e9 relatado, mas nenhuma evid\u00eancia de necessidade de pls_cipma()/pls_nca() foi fornecida."),
        tr("Run pls_cipma() with declared theoretical bounds and supply cipma=.",
           "Execute pls_cipma() com limites te\u00f3ricos declarados e forne\u00e7a cipma=."))
  } else {
    add("necessity_cipma", "Necessity (cIPMA) when IPMA is reported",
        "Necessidade (cIPMA) quando IPMA \u00e9 relatado", "not_applicable",
        tr("No IPMA reported (ipma_reported=FALSE) and no necessity result supplied.",
           "Nenhum IPMA relatado (ipma_reported=FALSE) e nenhum resultado de necessidade fornecido."),
        tr("Set ipma_reported=TRUE when an IPMA enters the report.",
           "Defina ipma_reported=TRUE quando um IPMA entrar no relato."))
  }

  ## 10. bootstrap uncertainty
  if (!is.null(boot)) {
    add("bootstrap_uncertainty", "Bootstrap uncertainty (R, seed, level, interval, unit)",
        "Incerteza bootstrap (R, semente, n\u00edvel, intervalo, unidade)", "reported",
        sprintf("R=%s, seed=%s, level=%s, interval=%s, unit=%s",
                boot$R, ifelse(is.null(boot$seed), tr("not recorded", "n\u00e3o registrada"), boot$seed),
                boot$level, boot$interval, boot$unit),
        tr("Reuse the same bootstrap object across tables and figures.",
           "Reuse o mesmo objeto bootstrap em tabelas e figuras."))
  } else {
    add("bootstrap_uncertainty", "Bootstrap uncertainty (R, seed, level, interval, unit)",
        "Incerteza bootstrap (R, semente, n\u00edvel, intervalo, unidade)", "not_assessed",
        tr("No bootstrap object supplied or attached.",
           "Nenhum objeto bootstrap fornecido ou anexado."),
        tr("Supply boot=pls_bootstrap(fit, R=..., seed=...) for inferential claims.",
           "Forne\u00e7a boot=pls_bootstrap(fit, R=..., seed=...) para afirma\u00e7\u00f5es inferenciais."))
  }

  ## 11. method-choice sensitivity (settings recorded automatically)
  pkg_version <- tryCatch(as.character(utils::packageVersion("plsSEMflow")),
                          error = function(e) NA_character_)
  recorded <- paste0(
    "engine=", ifelse(is.na(engine), "not fitted", engine),
    ", estimator=", ifelse(is.na(estimator), "not fitted", estimator),
    ", weighting scheme=", ifelse(is.na(scheme), "not recorded", scheme),
    ", bootstrap=", if (is.null(boot)) "none supplied" else
      paste0("R=", boot$R, "/seed=", ifelse(is.null(boot$seed), "not recorded", boot$seed),
             "/", boot$interval, "/", boot$unit),
    ", R ", as.character(getRversion()), ", plsSEMflow ", pkg_version)
  if (!is.null(method_sensitivity)) {
    add("method_sensitivity", "Method-choice sensitivity (estimator, weighting, bootstrap/seed, versions)",
        "Sensibilidade \u00e0 escolha do m\u00e9todo (estimador, pondera\u00e7\u00e3o, bootstrap/semente, vers\u00f5es)",
        "reported",
        paste0(recorded, "; ", tr("sensitivity summary: ", "resumo de sensibilidade: "),
               .pls_audit_describe(method_sensitivity)),
        tr("Same model and data can give different outcomes under defensible method choices; report what changed and what did not.",
           "Mesmo modelo e dados podem dar resultados diferentes sob escolhas defens\u00e1veis de m\u00e9todo; relate o que mudou e o que n\u00e3o mudou."))
  } else {
    add("method_sensitivity", "Method-choice sensitivity (estimator, weighting, bootstrap/seed, versions)",
        "Sensibilidade \u00e0 escolha do m\u00e9todo (estimador, pondera\u00e7\u00e3o, bootstrap/semente, vers\u00f5es)",
        "not_assessed",
        paste0(recorded, "; ", tr("settings recorded, but no sensitivity check supplied.",
                                   "configura\u00e7\u00f5es registradas, mas nenhuma verifica\u00e7\u00e3o de sensibilidade fornecida.")),
        tr("Check sensitivity to estimator/weighting scheme/bootstrap seed (and report software versions); supply method_sensitivity= with the summary.",
           "Verifique sensibilidade a estimador/esquema de pondera\u00e7\u00e3o/semente do bootstrap (e relate vers\u00f5es de software); forne\u00e7a method_sensitivity= com o resumo."))
  }

  checklist <- do.call(rbind, rows); rownames(checklist) <- NULL
  settings <- list(lang = lang, engine = engine, estimator = estimator,
                   weighting_scheme = scheme, representation = rep_norm,
                   ipma_reported = ipma_reported,
                   bootstrap = if (is.null(boot)) NULL else
                     list(R = boot$R, seed = boot$seed, level = boot$level,
                          interval = boot$interval, unit = boot$unit),
                   software = list(R = as.character(getRversion()),
                                   plsSEMflow = pkg_version))
  structure(list(issues = unique(issues), warnings = unique(warnings),
                 notes = unique(notes), checklist = checklist,
                 settings = settings, model = model$name),
            class = "plssem_audit")
}

#' Print an audit
#'
#' Prints the issues, warnings, notes and reviewer checklist of a
#' [pls_audit()] result. Checklist items marked `not_assessed` have no
#' evidence supplied and are not approvals.
#' @param x Audit object.
#' @param ... Unused.
#' @return `x`, invisibly.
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
#' print(pls_audit(fit))
#' @export
print.plssem_audit <- function(x, ...) {
  cat("<plsSEMflow audit>", x$model, "\n")
  for (nm in c("issues", "warnings", "notes")) {
    cat("\n", toupper(nm), "\n", sep = ""); v <- x[[nm]]
    if (!length(v)) cat("  None detected by automated checks.\n")
    else for (z in v) cat(" - ", z, "\n", sep = "")
  }
  if (!is.null(x$checklist)) {
    cat("\nCHECKLIST (not_assessed = no evidence supplied, not approval)\n")
    for (i in seq_len(nrow(x$checklist)))
      cat(" - ", x$checklist$item[i], ": ", x$checklist$status[i], "\n", sep = "")
  }
  invisible(x)
}
