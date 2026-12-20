#' Prepare an auditable publication table
#'
#' Native fit tables, external point tables and separate, already calculated prediction and conditional
#' results. Stable machine-readable column names and unrounded numeric values
#' are retained. Notes describe the actual procedure and its limitations.
#' @param x Fitted model, native prediction result, conditional result,
#'   engine comparison or native MGA result, as appropriate to component.
#' @param component Table to extract. See Details.
#' @param boot Optional native bootstrap from the same fit, for paths, loadings,
#'   weights, effects, mediation and bootstrap_diagnostics. No automatic bootstrap is triggered.
#' @param lang Language of notes and fit-based interpretation, en or pt.
#'   For precomputed results the original interpretation language is preserved.
#' @param interpretation Include the interpretation column if available.
#' @param R Number of new correlation bootstrap draws for htmt/htmt2 only.
#' @param seed Optional seed for correlation bootstrap.
#' @param level Confidence level for correlation bootstrap.
#' @param cluster Optional cluster column for correlation bootstrap.
#' @param htmt_ref,vif_ref Descriptive reference thresholds.
#' @return A data frame with publication_notes and publication_settings attributes.
#' @details Fit components: paths, loadings, weights, reliability, measurement,
#'   htmt, htmt2, fornell_larcker, cross_loadings, formative_vif, effects,
#'   direct, indirect, total, mediation, r2, f2, vif, audit, audit_checklist
#'   and bootstrap_diagnostics.
#'   The latter extracts the full extended bootstrap table with its actual interval method. Separate result
#'   components: prediction, prediction_folds, conditional_coefficients,
#'   conditional_curve, conditional_slopes, engine_comparison, engine_status,
#'   mga, and the diagnostic-layer tables copied unchanged from their result
#'   objects (numbers are never recomputed): nca and nca_bottleneck from
#'   [pls_nca()], cipma and cipma_bottleneck from [pls_cipma()], cta from
#'   [pls_cta()], fit_test (HI95/HI99) from [pls_fit_test()], cmb and
#'   cmb_marker from [pls_cmb()], missing and missing_patterns from
#'   [pls_missing()], model_select, model_select_pairwise and
#'   model_select_cvpat from [pls_model_select()], conditional_mediation and
#'   conditional_mediation_index from [pls_conditional_mediation()], and
#'   audit_checklist from a [pls_audit()] result (or a fit, audited with
#'   default evidence). IPMA and MICOM require validated backend-specific extractors.
#'   External continuous first-order fits support point estimates and selected input diagnostics and derived effects. cSEM paths support provenance-checked percentile/basic intervals.
#'   Derived effects use marginal percentile intervals, not necessarily the
#'   method stored for individual paths. No interval is manufactured for
#'   diagnostics that do not have one. Precomputed results are not joined to fits.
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
#' tab <- pls_publication_table(fit, component = "paths", boot = boot,
#'                              lang = "pt")
#' tab[, c("from", "to", "estimate", "conf_low", "conf_high", "interpretation")]
#' # Diagnostic-layer tables are copied unchanged from their result objects:
#' cta <- pls_cta(fit, R = 99L, seed = 1L)
#' pls_publication_table(cta, component = "cta")[, c("construct", "verdict")]
#' aud <- pls_audit(fit, representation = "composite", cta = cta)
#' pls_publication_table(aud, component = "audit_checklist")[, c("item", "status")]
#' @export
pls_publication_table <- function(x, component = c("paths", "loadings", "weights",
    "reliability", "measurement", "htmt", "htmt2", "fornell_larcker", "cross_loadings",
    "formative_vif", "effects", "direct", "indirect", "total", "mediation", "r2", "f2", "vif", "audit",
    "prediction", "prediction_folds", "conditional_coefficients", "conditional_curve", "conditional_slopes",
    "engine_comparison", "engine_status", "mga", "bootstrap_diagnostics",
    "nca", "nca_bottleneck", "cipma", "cipma_bottleneck", "cta", "fit_test",
    "cmb", "cmb_marker", "missing", "missing_patterns", "model_select",
    "model_select_pairwise", "model_select_cvpat", "conditional_mediation",
    "conditional_mediation_index", "audit_checklist"), boot = NULL, lang = c("en", "pt"),
    interpretation = TRUE, R = 0L, seed = NULL, level = .95, cluster = NULL,
    htmt_ref = .90, vif_ref = 5) {
  component <- match.arg(component); lang <- match.arg(lang)
  translate_pub <- function(en, pt) if(lang == "pt") pt else en
  if (!is.logical(interpretation) || length(interpretation)!=1L || is.na(interpretation))
    .pls_abort("interpretation must be TRUE or FALSE.")
  if (!is.numeric(R) || length(R)!=1L || !is.finite(R) || R<0 || R!=floor(R) || R>.Machine$integer.max)
    .pls_abort("R must be a nonnegative integer.")
  correlation <- component %in% c("htmt","htmt2")
  if (!correlation && (R!=0L || !is.null(seed) || !is.null(cluster)))
    .pls_abort("R, seed and cluster are only for HTMT/HTMT2; supply a bootstrap object for other supported intervals.")
  path_component <- component %in% c("paths","loadings","weights")
  effect_component <- component %in% c("effects","direct","indirect","total","mediation")
  if (!is.null(boot) && !(path_component || effect_component || component=="bootstrap_diagnostics")) .pls_abort("Bootstrap is not supported for this table component.")
  notes <- character(); settings <- list(component=component,lang=lang)
  if (inherits(x,"plssem_fit") && !identical(x$engine,"native")) {
    if(R!=0L || !is.null(seed) || !is.null(cluster)) .pls_abort("External input diagnostics are point estimates only.")
    if(!is.null(boot) && component!="paths") .pls_abort("External unified intervals currently support cSEM paths only.")
    if(!component %in% c("paths","loadings","weights","r2","htmt","htmt2","formative_vif","effects","direct","indirect","total")) .pls_abort("Unsupported external publication component; use backend-specific assessment.")
    route <- if(effect_component) "effects" else component
    dat <- if(is.null(boot)) pls_backend_table(x,route) else pls_backend_interval(x,boot)
    settings <- utils::modifyList(settings,attr(dat,"backend_source"),keep.null=TRUE)
    if(is.null(boot)) settings$R <- 0L
    notes <- translate_pub("Backend point estimates retain engine orientation and scale. Input diagnostics describe supplied data, not verified engine rows. Derived effects assume linear compatible path scales. Runtime validation pending.","Estimativas pontuais preservam orienta\u00e7\u00e3o e escala do motor. Diagn\u00f3sticos dos dados descrevem os dados fornecidos, n\u00e3o linhas verificadas do motor. Efeitos derivados pressup\u00f5em caminhos lineares em escalas compat\u00edveis. Valida\u00e7\u00e3o em R pendente.")
    if(!is.null(boot)) notes <- c(notes,translate_pub("cSEM marginal intervals; successful draw counts unknown; verify admissibility and independent units.","Intervalos marginais cSEM; n\u00famero de r\u00e9plicas v\u00e1lidas desconhecido; verifique admissibilidade e unidades independentes."))
    if(effect_component && component!="effects") dat <- dat[dat$effect %in% switch(component,direct="direct",indirect=c("specific_indirect","total_indirect"),total="total"),,drop=FALSE]
    if(is.null(boot) && (path_component || effect_component)) {
      dat$boot_se <- dat$conf_low <- dat$conf_high <- rep(NA_real_,nrow(dat))
      dat$R <- rep(0L,nrow(dat)); dat$CI_method <- rep(NA_character_,nrow(dat))
    }
  } else if (inherits(x,"plssem_fit")) {
    if (!isTRUE(x$native$converged)) .pls_abort("A converged native fit is required for fit tables.")
    settings$engine <- x$engine; settings$n_rows <- nrow(x$native$data_used)
    notes <- translate_pub("Native score-based estimates; verify measurement and experimental units.","Estimativas nativas baseadas em escores; verifique medi\u00e7\u00e3o e unidades experimentais.")
    if (!is.null(boot) && (!inherits(boot,"plssem_bootstrap") || !identical(boot$engine,"native") || !identical(boot$reference,.pls_boot_reference(x))))
      .pls_abort("Bootstrap provenance mismatch or missing; regenerate from this fit.")
    if (component=="bootstrap_diagnostics") {
      if (is.null(boot) || !isTRUE(boot$extended)) .pls_abort("Supply an extended native bootstrap from this fit.")
      dat <- pls_boot_ci(boot)
      dat$R <- rep(boot$R,nrow(dat)); dat$CI_method <- rep(boot$interval,nrow(dat))
      settings <- utils::modifyList(settings,list(R=boot$R,level=boot$level,interval=boot$interval,
        seed=boot$seed,unit=boot$unit,cluster=boot$cluster_name,n_units=boot$n_units,
        min_valid=boot$min_valid,min_valid_fraction=boot$min_valid_fraction),keep.null=TRUE)
      notes <- c(notes,translate_pub("Extended marginal intervals conditional on finite refits, including correlation diagnostics. Guard thresholds do not guarantee coverage.","Intervalos marginais ampliados condicionados a reajustes finitos, inclusive diagn\u00f3sticos de correla\u00e7\u00e3o. As guardas n\u00e3o garantem cobertura."),
        translate_pub("Fixed-score f2 within each refit; no re-estimated reduced PLS model. Inspect replicate diagnostics.","f\u00b2 com escores fixos em cada reajuste; sem reestimar o PLS reduzido. Examine o registro das r\u00e9plicas."),
        paste0("min_valid = ",boot$min_valid,"; min_valid_fraction = ",boot$min_valid_fraction))
      dat$interpretation <- vapply(dat$CI_status,function(status_boot) switch(status_boot,
        available=translate_pub("Marginal interval available; assess design and stability.","Intervalo marginal dispon\u00edvel; avalie delineamento e estabilidade."),
        undefined_reference=translate_pub("Undefined point statistic.","Estat\u00edstica pontual indefinida."),
        insufficient_draws=translate_pub("Insufficient valid draws.","R\u00e9plicas v\u00e1lidas insuficientes."),
        translate_pub("Interval undefined.","Intervalo indefinido.")),character(1))
    } else if (component %in% c("loadings","weights","reliability","measurement","htmt","htmt2","fornell_larcker","cross_loadings","formative_vif")) {
      a <- pls_measurement_assess(x)
      measure_cluster <- if(!is.null(boot) && identical(boot$unit,"cluster")) boot$cluster_name else cluster
      m <- pls_measurement_interpret(x,lang=lang,R=R,seed=seed,level=level,
        unit=if(is.null(measure_cluster)) "case" else "cluster",cluster=measure_cluster,htmt_ref=htmt_ref,vif_ref=vif_ref)
      notes <- c(notes,m$cautions); settings$n_units <- m$settings$n_units
      dat <- switch(component,loadings=a$loadings,weights=a$weights,reliability=a$reliability,
        measurement=m$table,htmt=m$htmt_intervals[m$htmt_intervals$metric=="HTMT",,drop=FALSE],
        htmt2=m$htmt_intervals[m$htmt_intervals$metric=="HTMT2",,drop=FALSE],
        fornell_larcker=m$table[m$table$metric=="Fornell-Larcker",,drop=FALSE],
        cross_loadings=m$cross_loadings,formative_vif=a$formative_vif)
      if (component %in% c("loadings","weights","formative_vif")) {
        metric <- switch(component,loadings="loading",weights="weight",formative_vif="VIF")
        d <- m$table[m$table$metric==metric,,drop=FALSE]
        dat$interpretation <- d$interpretation[match(paste(dat$construct,dat$indicator,sep="\r"),paste(d$construct,d$target,sep="\r"))]
      }
      if(component=="reliability") {
        dat$interpretation <- vapply(dat$construct,function(cn) {
          d <- m$table[m$table$construct==cn & m$table$metric %in% c("alpha","rhoC","AVE"),,drop=FALSE]
          paste(paste(d$metric,d$interpretation,sep=": "),collapse="; ")
        },character(1))
      }
      if(component=="cross_loadings") dat$interpretation <- ifelse(dat$own,
        translate_pub("Assigned score correlation.","Correla\u00e7\u00e3o com escore atribu\u00eddo."),
        translate_pub("Other score correlation; inspect discriminant validity.","Correla\u00e7\u00e3o com outro escore; examine validade discriminante."))
      if (correlation) {
        settings <- utils::modifyList(settings,m$settings,keep.null=TRUE)
        dat$CI_method <- rep(if(R>0L) "percentile" else NA_character_,nrow(dat))
      }
    } else if (effect_component || component %in% c("r2","f2","vif")) {
      s <- pls_structural_interpret(x,boot=boot,lang=lang)
      settings <- utils::modifyList(settings,s$settings,keep.null=TRUE); notes <- c(notes,s$cautions)
      dat <- if (effect_component && component!="mediation") {
        e <- s$effects
        if(component=="direct") e[e$effect=="direct",,drop=FALSE] else
        if(component=="indirect") e[e$effect %in% c("specific_indirect","total_indirect"),,drop=FALSE] else
        if(component=="total") e[e$effect=="total",,drop=FALSE] else e
      } else s[[component]]
    } else if (component=="audit_checklist") {
      aud <- pls_audit(x, lang=lang)
      dat <- aud$checklist
      settings <- utils::modifyList(settings,aud$settings,keep.null=TRUE)
      notes <- c(notes,translate_pub("Reviewer checklist with default evidence only; not_assessed means no evidence was supplied, not approval. Feed pls_audit() with diagnostic objects for a complete checklist.","Checklist do revisor apenas com evid\u00eancia padr\u00e3o; not_assessed significa nenhuma evid\u00eancia fornecida, n\u00e3o aprova\u00e7\u00e3o. Alimente pls_audit() com objetos diagn\u00f3sticos para um checklist completo."))
    } else if (component %in% c("paths","audit")) {
      dat <- pls_table(x,component=component,boot=FALSE)
    } else .pls_abort(paste0("Component \"",component,"\" requires its separate result object, not a fit; see ?pls_publication_table."))
    if(path_component && !is.null(boot)) {
      keys <- switch(component,paths=paste0("path::",dat$from," -> ",dat$to),
        loadings=paste0("loading::",dat$construct," =~ ",dat$indicator),
        weights=paste0("weight::",dat$construct," <~ ",dat$indicator))
      if(!nrow(dat)) keys <- character()
      if (anyDuplicated(keys) || !all(keys %in% colnames(boot$draws)) || !all(keys %in% boot$table$parameter) || nrow(boot$draws)!=boot$R)
        .pls_abort("Bootstrap parameter keys or draws do not match table.")
      ci <- boot$table[match(keys,boot$table$parameter),,drop=FALSE]
      nv <- colSums(is.finite(boot$draws[,keys,drop=FALSE])); valid <- nv/boot$R
      dat$boot_se <- ci$boot_se; dat$conf_low <- ci$conf_low; dat$conf_high <- ci$conf_high
      dat$n_valid <- unname(nv); dat$valid_fraction <- unname(valid)
      suppress <- nv<20L | valid<.90 | !is.finite(dat$conf_low) | !is.finite(dat$conf_high)
      dat$conf_low[suppress] <- dat$conf_high[suppress] <- NA_real_
      dat$R <- rep(boot$R,nrow(dat)); dat$CI_method <- rep(boot$interval,nrow(dat))
      settings <- utils::modifyList(settings,list(R=boot$R,level=boot$level,interval=boot$interval,
        seed=boot$seed,unit=boot$unit,cluster=boot$cluster_name,
        n_units=if(boot$unit=="cluster") boot$n_clusters else settings$n_rows),keep.null=TRUE)
      notes <- c(notes,translate_pub("Marginal intervals suppressed below 20 valid draws or 90% valid; guards do not guarantee coverage.","Intervalos marginais omitidos abaixo de 20 r\u00e9plicas v\u00e1lidas ou 90% v\u00e1lidas; guardas n\u00e3o garantem cobertura."))
    }
    if (is.null(boot) && path_component) {
      dat$boot_se <- dat$conf_low <- dat$conf_high <- rep(NA_real_,nrow(dat))
      dat$n_valid <- rep(0L,nrow(dat)); dat$valid_fraction <- rep(NA_real_,nrow(dat))
      dat$R <- rep(0L,nrow(dat)); dat$CI_method <- rep(NA_character_,nrow(dat))
      settings$R <- 0L
    }
    if(component=="paths") dat$interpretation <- vapply(seq_len(nrow(dat)),function(i) {
      if(!is.finite(dat$estimate[i])) return(translate_pub("Undefined estimate.","Estimativa indefinida."))
      direction <- if(dat$estimate[i]>0) translate_pub("Positive association.","Associa\u00e7\u00e3o positiva.") else if(dat$estimate[i]<0) translate_pub("Negative association.","Associa\u00e7\u00e3o negativa.") else translate_pub("Zero estimate.","Estimativa nula.")
      evidence <- if(!all(is.finite(c(dat$conf_low[i],dat$conf_high[i])))) translate_pub("Interval unavailable.","Intervalo indispon\u00edvel.") else if(dat$conf_low[i]>0 || dat$conf_high[i]<0) translate_pub("Marginal interval excludes zero.","Intervalo marginal exclui zero.") else translate_pub("Interval includes zero; not proof of absence.","Intervalo inclui zero; n\u00e3o comprova aus\u00eancia.")
      paste(direction,evidence)
    },character(1))
  } else if (inherits(x,"plssem_prediction") && component %in% c("prediction","prediction_folds")) {
    dat <- x[[if(component=="prediction") "summary" else "folds"]]
    settings <- utils::modifyList(settings,x$settings,keep.null=TRUE); settings$engine <- "native"
    notes <- x$cautions
  } else if (component %in% c("conditional_coefficients","conditional_curve","conditional_slopes") &&
      is.list(x) && identical(x$settings$method,"fixed-score regression")) {
    dat <- x[[sub("^conditional_","",component)]]
    settings <- utils::modifyList(settings,x$settings,keep.null=TRUE); settings$engine <- "native"
    settings$R <- x$bootstrap$R; settings$unit <- if(is.null(settings$cluster)) "case" else "cluster"
    settings$interval <- if(settings$R>0L) "percentile" else NULL
    dat$R <- rep(settings$R,nrow(dat)); dat$valid_fraction <- if(settings$R>0L) dat$n_valid/settings$R else rep(NA_real_,nrow(dat))
    dat$CI_method <- rep(if(settings$R>0L) "percentile" else NA_character_,nrow(dat))
    notes <- x$cautions
  } else if (inherits(x,"plssem_engine_comparison") && component %in% c("engine_comparison","engine_status")) {
    dat <- x[[if(component=="engine_comparison") "comparison" else "status"]]; settings$reference <- x$reference
    notes <- translate_pub("Descriptive engine comparison; equivalence is not established by small differences.","Compara\u00e7\u00e3o descritiva entre motores; diferen\u00e7as pequenas n\u00e3o estabelecem equival\u00eancia.")
  } else if (inherits(x,"plssem_mga") && component=="mga") {
    dat <- x$comparison
    # The legacy procedure does not establish measurement invariance or aligned
    # between-group estimands. Do not promote its tail proportion to a p-value.
    if("p_two_sided" %in% names(dat)) names(dat)[names(dat)=="p_two_sided"] <- "legacy_tail_proportion"
    settings$engine <- "native"; settings$group_bootstrap <- lapply(x$bootstraps,function(b) list(R=b$R,seed=b$seed,unit=b$unit,level=b$level,interval=b$interval))
    notes <- translate_pub("Exploratory legacy group differences; measurement invariance and independent group sampling must be checked. Tail proportion is not a calibrated p-value.","Diferen\u00e7as explorat\u00f3rias do procedimento legado; verifique invari\u00e2ncia de medi\u00e7\u00e3o e independ\u00eancia dos grupos. Propor\u00e7\u00e3o de cauda n\u00e3o \u00e9 valor de p calibrado.")
  } else if (component %in% c("nca","nca_bottleneck","cipma","cipma_bottleneck","cta",
      "fit_test","cmb","cmb_marker","missing","missing_patterns","model_select",
      "model_select_pairwise","model_select_cvpat","conditional_mediation",
      "conditional_mediation_index","audit_checklist")) {
    # Diagnostic-layer tables: copied unchanged from the result object;
    # numbers are never recomputed here.
    spec <- switch(component,
      nca=list(cls="plssem_nca",field="table",fn="pls_nca()"),
      nca_bottleneck=list(cls="plssem_nca",field="bottleneck",fn="pls_nca()"),
      cipma=list(cls="plssem_cipma",field="table",fn="pls_cipma()"),
      cipma_bottleneck=list(cls="plssem_cipma",field="bottleneck",fn="pls_cipma()"),
      cta=list(cls="plssem_cta",field="table",fn="pls_cta()"),
      fit_test=list(cls="plssem_fit_test",field="table",fn="pls_fit_test()"),
      cmb=list(cls="plssem_cmb",field="table",fn="pls_cmb()"),
      cmb_marker=list(cls="plssem_cmb",field="marker_table",fn="pls_cmb()"),
      missing=list(cls="plssem_missing",field="table",fn="pls_missing()"),
      missing_patterns=list(cls="plssem_missing",field="patterns",fn="pls_missing()"),
      model_select=list(cls="plssem_model_select",field="table",fn="pls_model_select()"),
      model_select_pairwise=list(cls="plssem_model_select",field="pairwise",fn="pls_model_select()"),
      model_select_cvpat=list(cls="plssem_model_select",field="cvpat",fn="pls_model_select()"),
      conditional_mediation=list(cls="plssem_conditional_mediation",field="table",fn="pls_conditional_mediation()"),
      conditional_mediation_index=list(cls="plssem_conditional_mediation",field="index",fn="pls_conditional_mediation()"),
      audit_checklist=list(cls="plssem_audit",field="checklist",fn="pls_audit()"))
    if (!inherits(x,spec$cls))
      .pls_abort(paste0("Component \"",component,"\" requires a ",spec$fn," result object."))
    dat <- x[[spec$field]]
    if (is.null(dat) || (is.data.frame(dat) && !nrow(dat))) {
      hint <- switch(component,
        cmb_marker=" Supply marker= to pls_cmb() for the marker table.",
        model_select_cvpat=" Add \"cvpat_csem\" to criteria in pls_model_select(); native score loss is not CVPAT.",
        model_select_pairwise=" Request criteria including \"score_loss\" in pls_model_select() for paired score-loss differences.",
        missing_patterns=" Patterns are recorded by pls_missing() for every method; this object has none.",
        "")
      .pls_abort(paste0("Result object has no ",spec$field," table for component \"",component,"\".",hint))
    }
    if (!is.null(x$settings)) settings <- utils::modifyList(settings,x$settings,keep.null=TRUE)
    settings$engine <- if (!is.null(x$settings$engine)) x$settings$engine else "native"
    notes <- if (!is.null(x$cautions)) x$cautions else character()
    if (component=="audit_checklist")
      notes <- c(notes,translate_pub("not_assessed means no evidence was supplied, not approval.","not_assessed significa nenhuma evid\u00eancia fornecida, n\u00e3o aprova\u00e7\u00e3o."))
    if (component %in% c("nca","nca_bottleneck","cipma","cipma_bottleneck"))
      notes <- c(notes,translate_pub("Necessity (must-have) complements importance/performance (should-have); it is not sufficiency or causality.","Necessidade (must-have) complementa import\u00e2ncia/performance (should-have); n\u00e3o \u00e9 sufici\u00eancia nem causalidade."))
    if (component=="fit_test")
      notes <- c(notes,translate_pub("Decisions compare each discrepancy with HI95/HI99; never report an isolated SRMR < 0.08 verdict.","As decis\u00f5es comparam cada discrep\u00e2ncia com HI95/HI99; nunca relate um veredito isolado de SRMR < 0,08."))
    if (component=="model_select")
      notes <- c(notes,translate_pub("BIC/GM are in-sample criteria on estimated scores; Akaike weights derive from BIC differences; cv_score_loss is native construct-score loss, not CVPAT.","BIC/GM s\u00e3o crit\u00e9rios em amostra sobre escores estimados; pesos de Akaike derivam de diferen\u00e7as de BIC; cv_score_loss \u00e9 perda nativa de escore de construto, n\u00e3o CVPAT."))
    if (component %in% c("conditional_mediation","conditional_mediation_index"))
      notes <- c(notes,translate_pub("Declared two-stage score formulation; moderator values are in standardized score units of the original sample.","Formula\u00e7\u00e3o two-stage de escores declarada; valores do moderador est\u00e3o em unidades de escore padronizado da amostra original."))
  } else .pls_abort("Unsupported result/component combination; IPMA and MICOM require validated backend-specific extraction.")
  if (!is.data.frame(dat)) .pls_abort("Result does not contain the expected data frame.")
  if (!interpretation && "interpretation" %in% names(dat)) dat$interpretation <- NULL
  # Preserve source language on already calculated interpretations; use requested
  # language only for new notes. Metadata are explicit, not inferred from labels.
  diagnostic_component <- component %in% c("nca","nca_bottleneck","cipma","cipma_bottleneck",
    "cta","fit_test","cmb","cmb_marker","missing","missing_patterns","model_select",
    "model_select_pairwise","model_select_cvpat","conditional_mediation",
    "conditional_mediation_index","audit_checklist")
  if(!diagnostic_component && !is.null(settings$R) && settings$R>0L) {
    fmt <- function(v) if(is.null(v)) translate_pub("not recorded","n\u00e3o registrado") else paste(v,collapse=", ")
    notes <- c(notes,paste0("R = ",fmt(settings$R),"; ",translate_pub("level","n\u00edvel")," = ",fmt(settings$level),
      "; ",translate_pub("method","m\u00e9todo")," = ",fmt(settings$interval),"; ",translate_pub("seed","semente")," = ",fmt(settings$seed),
      "; ",translate_pub("unit","unidade")," = ",fmt(settings$unit),"; ",translate_pub("cluster","conglomerado")," = ",fmt(settings$cluster),
      "; N units = ",fmt(settings$n_units)))
  }
  attr(dat,"publication_notes") <- unique(notes)
  attr(dat,"publication_settings") <- settings
  dat
}
