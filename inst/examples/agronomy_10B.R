# Simulated soil-health and independent-group teaching example; not a package API.
agronomy_10b_data <- function(n_per_group=120L, seed=1026L,
                               scenario=c("common_measurement","changed_measurement")) {
  scenario <- match.arg(scenario)
  stopifnot(is.numeric(n_per_group),length(n_per_group)==1L,is.finite(n_per_group),
    n_per_group>=20,n_per_group==floor(n_per_group),n_per_group<=.Machine$integer.max/2,
    is.numeric(seed),length(seed)==1L,is.finite(seed),seed==floor(seed),abs(seed)<=.Machine$integer.max)
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv)
  on.exit(if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else
    if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(seed)
  generate <- function(group) {
    n <- n_per_group
    eps <- function(sd=1) stats::rnorm(n,sd=sd)
    proxy <- function(z,loading=1) loading*z+eps(.35)
    bg <- eps()
    d <- data.frame(plot_id=sprintf("%s_%04d",group,seq_len(n)),management=rep(group,n),
                    data_origin=rep("SIMULATED / SIMULADO",n),scenario=rep(scenario,n))
    d$organic_matter <- .4*bg+eps(.8)
    d$particulate_c <- .4*bg+eps(.8)
    d$labile_c <- .3*bg+eps(.8)
    resources <- .45*d$organic_matter+.35*d$particulate_c+.40*d$labile_c
    biomass <- .65*resources+eps(.65)
    beta <- if(group=="A") .40 else .70
    enzyme <- beta*biomass+eps(.65)
    aggregation <- .55*enzyme+.20*resources+eps(.65)
    quality <- .60*aggregation+.25*biomass+eps(.60)
    d$microbial_c <- proxy(biomass); d$microbial_n <- proxy(biomass); d$microbial_p <- proxy(biomass)
    d$dehydrogenase <- proxy(enzyme); d$phosphatase <- proxy(enzyme)
    d$beta_glucosidase <- proxy(enzyme,if(scenario=="changed_measurement" && group=="B") .35 else 1)
    d$aggregate_stability <- proxy(aggregation); d$water_stable_aggregates <- proxy(aggregation)
    d$aggregate_diameter <- proxy(aggregation)
    d$infiltration <- proxy(quality); d$water_retention <- proxy(quality); d$root_penetrability <- proxy(quality)
    d
  }
  d <- rbind(generate("A"),generate("B"))
  model <- plsSEMflow::pls_model(
    plsSEMflow::pls_measurement(
      plsSEMflow::pls_composite("RESOURCES",c("organic_matter","particulate_c","labile_c"),mode="B"),
      plsSEMflow::pls_reflective("BIOMASS",c("microbial_c","microbial_n","microbial_p")),
      plsSEMflow::pls_reflective("ENZYME",c("dehydrogenase","phosphatase","beta_glucosidase")),
      plsSEMflow::pls_reflective("AGGREGATION",c("aggregate_stability","water_stable_aggregates","aggregate_diameter")),
      plsSEMflow::pls_reflective("QUALITY",c("infiltration","water_retention","root_penetrability"))),
    plsSEMflow::pls_structural(
      plsSEMflow::pls_path("RESOURCES","BIOMASS"),plsSEMflow::pls_path("BIOMASS","ENZYME"),
      plsSEMflow::pls_path("ENZYME","AGGREGATION"),plsSEMflow::pls_path("RESOURCES","AGGREGATION"),
      plsSEMflow::pls_path("AGGREGATION","QUALITY"),plsSEMflow::pls_path("BIOMASS","QUALITY")),
    name="Simulated soil health")
  list(data=d,model=model,n_per_group=n_per_group,seed=seed,scenario=scenario,
       truth=data.frame(group=c("A","B"),biomass_to_enzyme=c(.40,.70),
         beta_glucosidase_loading=c(1,if(scenario=="changed_measurement") .35 else 1)),
       origin="SIMULATED / SIMULADO",unit="One independent simulated plot per row")
}

agronomy_10b_run <- function(n_per_group=120L,seed=1026L,R=199L,
                             scenario=c("common_measurement","changed_measurement"),
                             lang=c("pt","en"),output=NULL,graphics=!is.null(output),
                             influence=n_per_group<=50L) {
  scenario <- match.arg(scenario); lang <- match.arg(lang)
  stopifnot(is.numeric(R),length(R)==1L,is.finite(R),R>=20,R==floor(R),R<=.Machine$integer.max,
    is.logical(graphics),length(graphics)==1L,!is.na(graphics),
    is.logical(influence),length(influence)==1L,!is.na(influence))
  if(graphics && is.null(output)) stop("Specify output for graphics exports.")
  if(!is.null(output)) {
    if(dir.exists(output) && length(list.files(output,all.files=TRUE,no..=TRUE))) stop("Use an empty output directory.")
    dir.create(output,recursive=TRUE,showWarnings=FALSE)
    if(!dir.exists(output)) stop("Cannot create output directory.")
  }
  z <- agronomy_10b_data(n_per_group,seed,scenario)
  design <- plsSEMflow::pls_design_audit(z$data,unit="plot_id",treatment="management",lang=lang)
  prep <- plsSEMflow::pls_preprocess_audit(z$model,design$data,cluster=".pls_cluster",lang=lang)
  planning <- plsSEMflow::pls_sample_size(c(.2,.3,.5),n_independent=n_per_group)
  mga <- plsSEMflow::pls_mga_uncertainty(z$model,design$data,group="management",cluster=".pls_cluster",R=R,seed=2026L,lang=lang)
  label <- if(lang=="pt") "DADOS SIMULADOS | Não constitui evidência agronômica" else "SIMULATED DATA | Not agronomic evidence"
  caution <- if(lang=="pt") "Exploratório: invariância de medição não estabelecida; contraste A menos B, sem teste calibrado." else "Exploratory: measurement invariance not established; A minus B contrast, no calibrated test."
  group_results <- list(); tables <- list()
  for(k in mga$groups) {
    f <- mga$fits[[k]]; b <- mga$bootstraps[[k]]
    m <- plsSEMflow::pls_measurement_interpret(f,lang=lang)
    st <- plsSEMflow::pls_structural_interpret(f,boot=b,lang=lang)
    pred <- plsSEMflow::pls_predict(f,folds=5L,repeats=2L,cluster=".pls_cluster",seed=3026L,lang=lang)
    j <- if(influence) plsSEMflow::pls_jackknife(f,unit="case") else NULL
    group_results[[k]] <- list(fit=f,boot=b,measurement=m,structural=st,prediction=pred,jackknife=j)
    for(comp in c("paths","effects","loadings","weights")) for(with_boot in c(FALSE,TRUE)) {
      nm <- paste(k,comp,if(with_boot) "bootstrap" else "point",sep="_")
      tables[[nm]] <- plsSEMflow::pls_publication_table(f,comp,boot=if(with_boot) b else NULL,lang=lang)
    }
    for(comp in c("measurement","htmt","htmt2","fornell_larcker","formative_vif","r2","f2","mediation"))
      tables[[paste(k,comp,sep="_")]] <- plsSEMflow::pls_publication_table(f,comp,boot=if(comp=="mediation") b else NULL,lang=lang)
    tables[[paste0(k,"_prediction")]] <- plsSEMflow::pls_publication_table(pred,"prediction",lang=lang)
  }
  contrasts <- mga$comparison
  attr(contrasts,"publication_notes") <- c(label,caution,mga$cautions,paste("R =",R,"; level =",mga$settings$level,"; seed = 2026; unit = plot"))
  tables$mga_exploratory <- contrasts
  point <- contrasts[,c("path","group1","group2","estimate1","estimate2","difference")]
  attr(point,"publication_notes") <- c(label,caution,"Point estimates only / Estimativas pontuais")
  tables$mga_point <- point
  for(nm in names(tables)) attr(tables[[nm]],"publication_notes") <- unique(c(label,attr(tables[[nm]],"publication_notes")))
  status <- data.frame(artifact=character(),state=character(),detail=character())
  optional <- function(name,action) {
    res <- tryCatch({action(); p <- file.path(output,name)
      if(!file.exists(p)||!isTRUE(file.info(p)$size>0)) stop("Missing or empty export.")
      list(state="created",detail="")},error=function(e) list(state="failed_or_unavailable",detail=conditionMessage(e)))
    status <<- rbind(status,data.frame(artifact=name,state=res$state,detail=res$detail))
  }
  if(!is.null(output)) {
    utils::write.csv(z$data,file.path(output,"SIMULATED_data.csv"),row.names=FALSE)
    utils::write.csv(transform(z$truth,data_origin="SIMULATED / SIMULADO"),file.path(output,"SIMULATED_generator_truth.csv"),row.names=FALSE)
    for(nm in names(tables)) {
      tab <- tables[[nm]]; tab$data_origin <- rep(z$origin,nrow(tab))
      utils::write.csv(tab,file.path(output,paste0(nm,".csv")),row.names=FALSE)
      writeLines(enc2utf8(attr(tables[[nm]],"publication_notes")),file.path(output,paste0(nm,"_notes.txt")),useBytes=TRUE)
    }
    for(nm in c("mga_point","mga_exploratory","A_effects_bootstrap","B_effects_bootstrap")) for(ext in c("docx","xlsx","html","tex")) {
      fname <- paste0(nm,".",ext)
      optional(fname,function() plsSEMflow::pls_format_table(tables[[nm]],file=file.path(output,fname),lang=lang))
    }
    if(graphics) {
      for(k in mga$groups) for(comp in c("path_diagram","effects","loadings","weights")) for(with_boot in c(FALSE,TRUE)) {
        f <- group_results[[k]]$fit; b <- if(with_boot) group_results[[k]]$boot else NULL
        tag <- paste(k,comp,if(with_boot) "bootstrap" else "point",sep="_")
        optional(paste0(tag,".pdf"),function() {
          p <- if(comp=="path_diagram") plsSEMflow::pls_path_diagram(f,boot=b,lang=lang) else plsSEMflow::pls_publication_plot(f,comp,boot=b,lang=lang)
          alt <- paste(label,k,attr(p,"pls_alt")); p <- p+ggplot2::labs(subtitle=paste(label,k))
          plsSEMflow::pls_save_plot(p,file.path(output,paste0(tag,".pdf")),width=12,height=8,alt_text=alt)
        })
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE)||!rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plsSEMflow::pls_interactive_plot(f,comp,boot=b,lang=lang)$widget
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(paste(label,k)))
          htmlwidgets::saveWidget(w,file.path(output,paste0(tag,".html")),selfcontained=TRUE)
        })
      }
      for(k in mga$groups) for(comp in c("htmt","htmt2","observed_predicted")) {
        plot_input <- if(comp=="observed_predicted") group_results[[k]]$prediction else group_results[[k]]$fit
        tag <- paste(k,comp,sep="_")
        optional(paste0(tag,".pdf"),function() {
          p <- plsSEMflow::pls_publication_plot(plot_input,comp,lang=lang)
          alt <- paste(label,k,attr(p,"pls_alt")); p <- p+ggplot2::labs(subtitle=paste(label,k))
          plsSEMflow::pls_save_plot(p,file.path(output,paste0(tag,".pdf")),width=12,height=8,alt_text=alt)
        })
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE)||!rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plsSEMflow::pls_interactive_plot(plot_input,comp,lang=lang)$widget
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(paste(label,k)))
          htmlwidgets::saveWidget(w,file.path(output,paste0(tag,".html")),selfcontained=TRUE)
        })
      }
      for(with_boot in c(FALSE,TRUE)) {
        tag <- if(with_boot) "mga_exploratory" else "mga_point"
        optional(paste0(tag,".pdf"),function() {
          d <- contrasts; d$path <- factor(d$path,levels=rev(d$path))
          p <- ggplot2::ggplot(d,ggplot2::aes(x=path,y=difference))+ggplot2::geom_hline(yintercept=0,linetype=2)
          if(with_boot) p <- p+ggplot2::geom_errorbar(data=d[is.finite(d$resample_low)&is.finite(d$resample_high),,drop=FALSE],ggplot2::aes(ymin=resample_low,ymax=resample_high),width=.2)
          p <- p+ggplot2::geom_point(colour="#0072B2")+ggplot2::coord_flip()+ggplot2::theme_minimal()+ggplot2::labs(x=NULL,y="A - B",title=label,caption=caution)
          plsSEMflow::pls_save_plot(p,file.path(output,paste0(tag,".pdf")),width=10,height=6,alt_text=paste(label,caution))
        })
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE)||!rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          d <- contrasts
          w <- plotly::plot_ly(d,x=~difference,y=~path,type="scatter",mode="markers",text=~paste(path,"A - B:",round(difference,3)),hoverinfo="text")
          if(with_boot) {
            v <- d[is.finite(d$resample_low)&is.finite(d$resample_high),,drop=FALSE]
            # Use segments: a percentile range need not contain its point estimate.
            if(nrow(v)) w <- plotly::add_segments(w,data=v,x=~resample_low,xend=~resample_high,y=~path,yend=~path,inherit=FALSE,showlegend=FALSE,hoverinfo="none")
          }
          w <- plotly::layout(w,xaxis=list(title="A - B"),yaxis=list(title=""),showlegend=FALSE)
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(label),htmltools::tags$p(caution))
          htmlwidgets::saveWidget(w,file.path(output,paste0(tag,".html")),selfcontained=TRUE)
        })
      }
    }
    utils::write.csv(status,file.path(output,"export_status.csv"),row.names=FALSE)
    writeLines(enc2utf8(c(label,caution,paste("N/group =",n_per_group,"; R =",R,"; scenario =",scenario),
      "MICOM not executed / MICOM não executado",mga$cautions,"Generator truth is unstandardized; not a PLS target.",
      "Inspect group measurement before structural results. Pilot R is not publication inference.",capture.output(sessionInfo()))),file.path(output,"READ_ME.txt"),useBytes=TRUE)
  }
  result <- list(specification=z,design=design,preprocessing=prep,planning=planning,mga=mga,
    groups=group_results,tables=tables,invariance=list(status="not_tested",common_specification=TRUE,
      simulated_loading_change=scenario=="changed_measurement",caution=caution),export_status=status)
  if(!is.null(output)) saveRDS(result,file.path(output,"SIMULATED_analysis.rds"))
  if(any(status$state=="failed_or_unavailable")) warning("Optional exports failed or were unavailable; inspect export_status.csv.")
  result
}
