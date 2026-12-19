# Standalone teaching examples. All values are simulated, dimensionless proxies.
# Source this file with the installed plsSEMflow package available.
# The functions below are examples, not new public package APIs.
agronomy_10a_data <- function(case = c("soil", "physiology"), n = 120L,
                              seed = 1025L) {
  case <- match.arg(case)
  stopifnot(is.numeric(n), length(n) == 1L, is.finite(n), n >= 20,
            n == floor(n), n <= .Machine$integer.max,
            is.numeric(seed), length(seed) == 1L, is.finite(seed),
            seed == floor(seed), abs(seed) <= .Machine$integer.max)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  eps <- function(sd = 1) stats::rnorm(n, sd = sd)
  proxy <- function(z) z + eps(.35)
  d <- data.frame(plot_id = sprintf("%s_%04d", case, seq_len(n)),
                  data_origin = rep("SIMULATED / SIMULADO", n))
  if (case == "soil") {
    # Fertility is an index of distinct soil properties, not a common factor.
    background <- eps()
    d$organic_matter <- .4 * background + eps(.8)
    d$cec <- .4 * background + eps(.8)
    d$available_p <- .3 * background + eps(.8)
    fertility <- .45*d$organic_matter + .35*d$cec + .40*d$available_p
    nutrition <- .7*fertility + eps(.65)
    vigor <- .65*nutrition + eps(.55)
    performance <- .55*vigor + .25*fertility + eps(.55)
    d$leaf_n <- proxy(nutrition); d$leaf_p <- proxy(nutrition); d$leaf_k <- proxy(nutrition)
    d$ndvi <- proxy(vigor); d$lai <- proxy(vigor); d$chlorophyll <- proxy(vigor)
    d$grain_yield <- proxy(performance); d$biomass <- proxy(performance); d$ear_mass <- proxy(performance)
    model <- plsSEMflow::pls_model(
      plsSEMflow::pls_measurement(
        plsSEMflow::pls_composite("FERTILITY", c("organic_matter","cec","available_p"), mode="B"),
        plsSEMflow::pls_reflective("NUTRITION", c("leaf_n","leaf_p","leaf_k")),
        plsSEMflow::pls_reflective("VIGOR", c("ndvi","lai","chlorophyll")),
        plsSEMflow::pls_reflective("PERFORMANCE", c("grain_yield","biomass","ear_mass"))),
      plsSEMflow::pls_structural(
        plsSEMflow::pls_path("FERTILITY","NUTRITION"),
        plsSEMflow::pls_path("NUTRITION","VIGOR"),
        plsSEMflow::pls_path("VIGOR","PERFORMANCE"),
        plsSEMflow::pls_path("FERTILITY","PERFORMANCE")), name="Simulated soil and crop")
  } else {
    # Positive orientation: higher values indicate better water status.
    water <- eps(); gas <- .65*water + eps(.65)
    photo <- .6*gas + eps(.65)
    performance <- .6*photo + .25*water + eps(.6)
    d$relative_water_content <- proxy(water); d$water_potential <- proxy(water); d$turgor <- proxy(water)
    d$stomatal_conductance <- proxy(gas); d$assimilation <- proxy(gas); d$transpiration <- proxy(gas)
    d$fv_fm <- proxy(photo); d$phi_psii <- proxy(photo); d$electron_transport <- proxy(photo)
    d$grain_yield <- proxy(performance); d$biomass <- proxy(performance); d$ear_mass <- proxy(performance)
    model <- plsSEMflow::pls_model(
      plsSEMflow::pls_measurement(
        plsSEMflow::pls_reflective("WATER_STATUS", c("relative_water_content","water_potential","turgor")),
        plsSEMflow::pls_reflective("GAS_EXCHANGE", c("stomatal_conductance","assimilation","transpiration")),
        plsSEMflow::pls_reflective("PHOTOCHEMISTRY", c("fv_fm","phi_psii","electron_transport")),
        plsSEMflow::pls_reflective("PERFORMANCE", c("grain_yield","biomass","ear_mass"))),
      plsSEMflow::pls_structural(
        plsSEMflow::pls_path("WATER_STATUS","GAS_EXCHANGE"),
        plsSEMflow::pls_path("GAS_EXCHANGE","PHOTOCHEMISTRY"),
        plsSEMflow::pls_path("PHOTOCHEMISTRY","PERFORMANCE"),
        plsSEMflow::pls_path("WATER_STATUS","PERFORMANCE")), name="Simulated crop physiology")
  }
  list(data=d, model=model, case=case, n=n, seed=seed,
       origin="SIMULATED / SIMULADO", unit="Independent simulated plot; one row per plot")
}

agronomy_10a_run <- function(case = c("soil", "physiology"), n = 120L,
                             seed = 1025L, R = 199L, lang = c("pt","en"),
                             output = NULL, graphics = !is.null(output),
                             influence = n <= 50L) {
  case <- match.arg(case); lang <- match.arg(lang)
  stopifnot(is.numeric(R), length(R)==1L, is.finite(R), R>=20, R==floor(R),
            is.logical(graphics), length(graphics)==1L, !is.na(graphics),
            is.logical(influence), length(influence)==1L, !is.na(influence))
  if (graphics && is.null(output)) stop("Specify output for graphics exports.")
  if (!is.null(output)) {
    if (dir.exists(output) && length(list.files(output, all.files=TRUE, no..=TRUE)))
      stop("Use an empty output directory to avoid overwriting results.")
    dir.create(output, recursive=TRUE, showWarnings=FALSE)
    if (!dir.exists(output)) stop("Cannot create output directory.")
  }
  z <- agronomy_10a_data(case,n,seed)
  design <- plsSEMflow::pls_design_audit(z$data, unit="plot_id", lang=lang)
  prep <- plsSEMflow::pls_preprocess_audit(z$model,design$data,cluster=".pls_cluster",lang=lang)
  planning <- plsSEMflow::pls_sample_size(c(.2,.3,.5), n_independent=n)
  fit <- plsSEMflow::pls_fit(z$model,design$data,engine="native",na_action="fail")
  measurement <- plsSEMflow::pls_measurement_interpret(fit,lang=lang)
  point <- plsSEMflow::pls_structural_interpret(fit,lang=lang)
  boot <- plsSEMflow::pls_bootstrap(fit,R=R,seed=2025L,extended=TRUE,
                                    unit="case",interval="percentile")
  structural <- plsSEMflow::pls_structural_interpret(fit,boot=boot,lang=lang)
  prediction <- plsSEMflow::pls_predict(fit,folds=5L,repeats=2L,seed=3025L,
                                       cluster=".pls_cluster",lang=lang)
  jack <- if(influence) plsSEMflow::pls_jackknife(fit,unit="case") else NULL
  tables <- list()
  for (component in c("paths","loadings","weights","effects")) {
    tables[[paste0(component,"_point")]] <- plsSEMflow::pls_publication_table(fit,component,lang=lang)
    tables[[paste0(component,"_bootstrap")]] <- plsSEMflow::pls_publication_table(fit,component,boot=boot,lang=lang)
  }
  for (component in c("measurement","htmt","htmt2","fornell_larcker","formative_vif","r2","f2","mediation")) {
    tables[[component]] <- plsSEMflow::pls_publication_table(fit,component,lang=lang,
                                  boot=if(component=="mediation") boot else NULL)
  }
  tables$bootstrap_diagnostics <- plsSEMflow::pls_publication_table(fit,"bootstrap_diagnostics",boot=boot,lang=lang)
  tables$prediction <- plsSEMflow::pls_publication_table(prediction,"prediction",lang=lang)
  label <- if(lang=="pt") "DADOS SIMULADOS | Não constitui evidência agronômica" else
    "SIMULATED DATA | Not agronomic evidence"
  for (nm in names(tables)) attr(tables[[nm]],"publication_notes") <- c(label,attr(tables[[nm]],"publication_notes"))
  status <- data.frame(artifact=character(),state=character(),detail=character())
  optional <- function(name, action) {
    result <- tryCatch({action(); f <- file.path(output,name)
      if(!file.exists(f) || !isTRUE(file.info(f)$size > 0)) stop("Export did not produce a nonempty file.")
      list(state="created",detail="")},
                       error=function(e) list(state="failed_or_unavailable",detail=conditionMessage(e)))
    status <<- rbind(status,data.frame(artifact=name,state=result$state,detail=result$detail))
  }
  if (!is.null(output)) {
    utils::write.csv(z$data,file.path(output,"SIMULATED_data.csv"),row.names=FALSE)
    utils::write.csv(transform(planning,data_origin="SIMULATED / SIMULADO"),file.path(output,"planning.csv"),row.names=FALSE)
    for(nm in names(tables)) {
      csv_table <- tables[[nm]]
      csv_table$data_origin <- rep("SIMULATED / SIMULADO",nrow(csv_table))
      utils::write.csv(csv_table,file.path(output,paste0(nm,".csv")),row.names=FALSE)
      writeLines(enc2utf8(attr(tables[[nm]],"publication_notes")),file.path(output,paste0(nm,"_notes.txt")),useBytes=TRUE)
    }
    for(ext in c("docx","xlsx","html","tex")) optional(paste0("effects_bootstrap.",ext),function()
      plsSEMflow::pls_format_table(tables$effects_bootstrap,file=file.path(output,paste0("effects_bootstrap.",ext)),lang=lang))
    if(graphics) {
      for(component in c("path_diagram","effects","loadings","weights")) for(with_boot in c(FALSE,TRUE)) {
        tag <- paste0(component,if(with_boot) "_bootstrap" else "_point")
        b <- if(with_boot) boot else NULL
        optional(paste0(tag,".pdf"),function() {
          g <- if(component=="path_diagram") plsSEMflow::pls_path_diagram(fit,boot=b,lang=lang) else
            plsSEMflow::pls_publication_plot(fit,component,boot=b,lang=lang)
          alt <- paste(label, attr(g,"pls_alt"))
          g <- g + ggplot2::labs(subtitle=label)
          plsSEMflow::pls_save_plot(g,file.path(output,paste0(tag,".pdf")),width=12,height=7,alt_text=alt)
        })
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE) || !rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plsSEMflow::pls_interactive_plot(fit,component,boot=b,lang=lang)$widget
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(label))
          htmlwidgets::saveWidget(w,file.path(output,paste0(tag,".html")),selfcontained=TRUE)
        })
      }
      for(component in c("htmt","htmt2","observed_predicted")) {
        plot_input <- if(component=="observed_predicted") prediction else fit
        optional(paste0(component,".pdf"),function() {
          g <- plsSEMflow::pls_publication_plot(plot_input,component,lang=lang)
          alt <- paste(label,attr(g,"pls_alt"))
          g <- g + ggplot2::labs(subtitle=label)
          plsSEMflow::pls_save_plot(g,file.path(output,paste0(component,".pdf")),width=10,height=7,alt_text=alt)
        })
        optional(paste0(component,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE) || !rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plsSEMflow::pls_interactive_plot(plot_input,component,lang=lang)$widget
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(label))
          htmlwidgets::saveWidget(w,file.path(output,paste0(component,".html")),selfcontained=TRUE)
        })
      }
    }
    utils::write.csv(status,file.path(output,"export_status.csv"),row.names=FALSE)
    writeLines(c(label, paste("N =",n,"R =",R), measurement$cautions,structural$cautions,
                 prediction$cautions, "Native score model; no latent causal or empirical claim.",
                 "Small R is a code pilot, not publication-scale inference.",
                 capture.output(sessionInfo())),file.path(output,"READ_ME.txt"),useBytes=TRUE)
  }
  result <- list(specification=z,design=design,preprocessing=prep,planning=planning,
                 fit=fit,measurement=measurement,point=point,boot=boot,structural=structural,
                 prediction=prediction,jackknife=jack,tables=tables,export_status=status)
  if(!is.null(output)) saveRDS(result,file.path(output,"SIMULATED_analysis.rds"))
  if(any(status$state=="failed_or_unavailable")) warning("Optional exports failed or were unavailable; inspect export_status.csv.")
  result
}
