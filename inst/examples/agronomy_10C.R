# Simulated mediation, moderation and nonlinear teaching cases. Not a public API.
# Independent plots only; dimensionless indicators; no empirical agronomic claims.
agronomy_10c_data <- function(scenario=c("moderation","quadratic"),n=120L,seed=1027L) {
  scenario <- match.arg(scenario)
  stopifnot(is.numeric(n),length(n)==1L,is.finite(n),n>=20,n==floor(n),n<=.Machine$integer.max,
    is.numeric(seed),length(seed)==1L,is.finite(seed),seed==floor(seed),abs(seed)<=.Machine$integer.max)
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv)
  on.exit(if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else
    if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(seed)
  eps <- function(sd=1) stats::rnorm(n,sd=sd)
  proxy <- function(z) z+eps(.25)
  x <- eps(); z <- eps(); m <- .60*x+.25*z+eps(.60)
  gamma <- if(scenario=="moderation") .35 else 0
  q <- if(scenario=="quadratic") -.25 else 0
  y <- .20*x+.55*m+.25*z+gamma*m*z+q*m^2+eps(.55)
  d <- data.frame(plot_id=sprintf("plot_%04d",seq_len(n)),data_origin="SIMULATED / SIMULADO",scenario=scenario,
    supply_assay_1=proxy(x),supply_assay_2=proxy(x),supply_assay_3=proxy(x),
    water_content=proxy(z),water_supply=proxy(z),water_status=proxy(z),
    leaf_n=proxy(m),leaf_p=proxy(m),leaf_k=proxy(m),
    grain_yield=proxy(y),biomass=proxy(y),ear_mass=proxy(y))
  model <- plsSEMflow::pls_model(plsSEMflow::pls_measurement(
    plsSEMflow::pls_reflective("SUPPLY",c("supply_assay_1","supply_assay_2","supply_assay_3")),
    plsSEMflow::pls_reflective("WATER",c("water_content","water_supply","water_status")),
    plsSEMflow::pls_reflective("NUTRITION",c("leaf_n","leaf_p","leaf_k")),
    plsSEMflow::pls_reflective("PERFORMANCE",c("grain_yield","biomass","ear_mass"))),
    plsSEMflow::pls_structural(plsSEMflow::pls_path("SUPPLY","NUTRITION"),
      plsSEMflow::pls_path("WATER","NUTRITION"),plsSEMflow::pls_path("SUPPLY","PERFORMANCE"),
      plsSEMflow::pls_path("WATER","PERFORMANCE"),plsSEMflow::pls_path("NUTRITION","PERFORMANCE")),
    name="Simulated main effects baseline")
  list(data=d,model=model,scenario=scenario,n=n,seed=seed,origin="SIMULATED / SIMULADO",
    unit="One independent simulated plot per row",
    truth=data.frame(a=.60,water_to_m=.25,direct=.20,b=.55,water_to_y=.25,interaction=gamma,quadratic=q))
}

# Teaching-only conditional path product. Both regressions use the SAME sampled
# rows. The original PLS scores and moderator grid are fixed throughout.
agronomy_10c_product <- function(scores,z_values,R=0L,seed=4027L,level=.95,lang=c("pt","en")) {
  lang <- match.arg(lang)
  tr <- function(pt,en) if(lang=="pt") pt else en
  s <- as.data.frame(scores)[,c("SUPPLY","WATER","NUTRITION","PERFORMANCE"),drop=FALSE]
  stopifnot(all(vapply(s,is.numeric,logical(1))),all(is.finite(as.matrix(s))),nrow(s)>5L,
    is.numeric(z_values),length(z_values)>0L,all(is.finite(z_values)),
    all(z_values>=min(s$WATER)&z_values<=max(s$WATER)),
    is.numeric(R),length(R)==1L,is.finite(R),R>=0,R==floor(R),R<=.Machine$integer.max,
    is.numeric(level),length(level)==1L,is.finite(level),level>0,level<1)
  n <- nrow(s); A <- with(s,cbind(1,SUPPLY,WATER)); B <- with(s,cbind(1,SUPPLY,NUTRITION,WATER,NUTRITION*WATER))
  estimate <- function(i) {
    aa <- stats::lm.fit(A[i,,drop=FALSE],s$NUTRITION[i]); bb <- stats::lm.fit(B[i,,drop=FALSE],s$PERFORMANCE[i])
    if(aa$rank<3L||bb$rank<5L||any(!is.finite(c(aa$coefficients,bb$coefficients)))) return(rep(NA_real_,4L))
    unname(c(aa$coefficients[2],bb$coefficients[c(2,3,5)])) # a,c',b,gamma
  }
  b <- estimate(seq_len(n)); if(anyNA(b)) stop("Rank-deficient score regressions.")
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv)
  on.exit(if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else
    if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(seed)
  draws <- matrix(NA_real_,R,4L,dimnames=list(NULL,c("a","direct","b","interaction")))
  for(i in seq_len(R)) draws[i,] <- tryCatch(estimate(sample.int(n,n,replace=TRUE)),error=function(e) rep(NA_real_,4L))
  valid <- stats::complete.cases(draws); nv <- sum(valid); D <- draws[valid,,drop=FALSE]
  product_draws <- outer(D[,1]*D[,3],rep(1,length(z_values)))+outer(D[,1]*D[,4],z_values)
  summarize <- function(est,mat) {
    ci <- matrix(NA_real_,length(est),2L)
    if(R>0L&&nv>=20L&&nv/R>=.90) ci <- t(vapply(seq_along(est),function(j)
      as.numeric(stats::quantile(mat[,j],c((1-level)/2,(1+level)/2),names=FALSE)),numeric(2)))
    data.frame(estimate=est,boot_se=if(nv>=2L) apply(mat,2,stats::sd) else rep(NA_real_,length(est)),
      conf_low=ci[,1],conf_high=ci[,2],n_valid=rep(nv,length(est)),R=rep(R,length(est)),
      valid_fraction=rep(if(R>0L) nv/R else NA_real_,length(est)))
  }
  tab <- cbind(z=z_values,summarize(b[1]*(b[3]+b[4]*z_values),product_draws))
  index <- cbind(term="a_times_interaction",summarize(b[1]*b[4],matrix(D[,1]*D[,4],ncol=1L)))
  interpret <- function(t) vapply(seq_len(nrow(t)),function(j) {
    if(!all(is.finite(c(t$conf_low[j],t$conf_high[j])))) tr("Intervalo indisponível.","Interval unavailable.") else
      if(t$conf_low[j]>0 || t$conf_high[j]<0) tr("Intervalo marginal exclui zero; associação exploratória.","Marginal interval excludes zero; exploratory association.") else
        tr("Intervalo inclui zero; não comprova ausência.","Interval includes zero; not proof of absence.")
  },character(1))
  tab$interpretation <- interpret(tab); index$interpretation <- interpret(index)
  notes <- c(tr("Produto indireto condicional exploratório sobre escores fixos; não é mediação latente nem causal.","Exploratory conditional indirect product on fixed scores; not latent or causal mediation."),
    tr("As duas regressões compartilham cada amostra bootstrap de parcelas independentes. A medição não é reestimada.","Both regressions share each bootstrap sample of independent plots. Measurement is not re-estimated."),
    tr("Valores de Z são fixados na amostra original. Examine suporte conjunto; intervalos percentis marginais, não simultâneos.","Z values are fixed in the original sample. Inspect joint support; marginal percentile intervals, not simultaneous."),
    tr("Guardas de 20 réplicas válidas e 90% de validade não garantem cobertura, especialmente com N reduzido.","Guards of 20 valid draws and 90% validity do not guarantee coverage, particularly with small N."),
    paste("N =",n,"; R =",R,"; level =",level,"; seed =",seed,"; unit = plot"))
  attr(tab,"publication_notes") <- notes; attr(index,"publication_notes") <- notes
  list(table=tab,index=index,coefficients=stats::setNames(b,c("a","direct","b","interaction")),draws=draws,cautions=notes)
}

agronomy_10c_run <- function(scenario = c("moderation", "quadratic"), n = 120L,
                             seed = 1027L, R = 199L, lang = c("pt","en"),
                             output = NULL, graphics = !is.null(output),
                             influence = n <= 50L) {
  scenario <- match.arg(scenario); lang <- match.arg(lang)
  stopifnot(is.numeric(R), length(R)==1L, is.finite(R), R>=20, R==floor(R), R<=.Machine$integer.max,
            is.logical(graphics), length(graphics)==1L, !is.na(graphics),
            is.logical(influence), length(influence)==1L, !is.na(influence))
  if (graphics && is.null(output)) stop("Specify output for graphics exports.")
  if (!is.null(output)) {
    if (dir.exists(output) && length(list.files(output, all.files=TRUE, no..=TRUE)))
      stop("Use an empty output directory to avoid overwriting results.")
    dir.create(output, recursive=TRUE, showWarnings=FALSE)
    if (!dir.exists(output)) stop("Cannot create output directory.")
  }
  z <- agronomy_10c_data(scenario,n,seed)
  design <- plsSEMflow::pls_design_audit(z$data, unit="plot_id", lang=lang)
  prep <- plsSEMflow::pls_preprocess_audit(z$model,design$data,cluster=".pls_cluster",lang=lang)
  planning <- plsSEMflow::pls_sample_size(c(.2,.3,.5), n_independent=n)
  fit <- plsSEMflow::pls_fit(z$model,design$data,engine="native",na_action="fail")
  measurement <- plsSEMflow::pls_measurement_interpret(fit,lang=lang)
  point <- plsSEMflow::pls_structural_interpret(fit,lang=lang)
  boot <- plsSEMflow::pls_bootstrap(fit,R=R,seed=2027L,extended=TRUE,
                                    unit="case",interval="percentile")
  structural <- plsSEMflow::pls_structural_interpret(fit,boot=boot,lang=lang)
  prediction <- plsSEMflow::pls_predict(fit,folds=5L,repeats=2L,seed=3027L,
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
  # Separate conditional models from the linear PLS baseline.
  args <- list(fit=fit,predictor="NUTRITION",outcome="PERFORMANCE",lang=lang)
  if(scenario=="moderation") {
    args$moderator <- "WATER"; args$controls <- "SUPPLY"
  } else {
    args$degree <- 2L; args$controls <- c("SUPPLY","WATER")
  }
  conditional_point <- do.call(plsSEMflow::pls_conditional_interpret,c(args,list(R=0L)))
  conditional <- do.call(plsSEMflow::pls_conditional_interpret,c(args,list(R=R,seed=4027L)))
  for(comp in c("conditional_coefficients","conditional_curve","conditional_slopes")) {
    tables[[paste0(comp,"_point")]] <- plsSEMflow::pls_publication_table(conditional_point,comp,lang=lang)
    tables[[paste0(comp,"_bootstrap")]] <- plsSEMflow::pls_publication_table(conditional,comp,lang=lang)
  }
  product_point <- product <- NULL
  if(scenario=="moderation") {
    zs <- unique(conditional$curve$z)
    product_point <- agronomy_10c_product(fit$native$scores,zs,lang=lang)
    product <- agronomy_10c_product(fit$native$scores,zs,R=R,lang=lang)
    tables$conditional_indirect_point <- product_point$table
    tables$conditional_indirect_bootstrap <- product$table
    tables$moderation_index_point <- product_point$index
    tables$moderation_index_bootstrap <- product$index
  }
  label <- if(lang=="pt") "DADOS SIMULADOS | Não constitui evidência agronômica" else
    "SIMULATED DATA | Not agronomic evidence"
  baseline <- if(lang=="pt") "Modelo linear de referência; não contém interação ou curvatura." else "Linear baseline; excludes interaction or curvature."
  for (nm in names(tables)) attr(tables[[nm]],"publication_notes") <- c(label,
    if(!grepl("^conditional_|^moderation_index",nm)) baseline else NULL,attr(tables[[nm]],"publication_notes"))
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
    utils::write.csv(transform(z$truth,data_origin=z$origin),file.path(output,"SIMULATED_generator_truth.csv"),row.names=FALSE)
    utils::write.csv(transform(planning,data_origin="SIMULATED / SIMULADO"),file.path(output,"planning.csv"),row.names=FALSE)
    for(nm in names(tables)) {
      csv_table <- tables[[nm]]
      csv_table$data_origin <- rep("SIMULATED / SIMULADO",nrow(csv_table))
      utils::write.csv(csv_table,file.path(output,paste0(nm,".csv")),row.names=FALSE)
      writeLines(enc2utf8(attr(tables[[nm]],"publication_notes")),file.path(output,paste0(nm,"_notes.txt")),useBytes=TRUE)
    }
    for(nm in c("effects_bootstrap","conditional_coefficients_bootstrap","conditional_slopes_bootstrap",
      if(scenario=="moderation") c("conditional_indirect_bootstrap","moderation_index_bootstrap")))
      for(ext in c("docx","xlsx","html","tex")) optional(paste0(nm,".",ext),function()
        plsSEMflow::pls_format_table(tables[[nm]],file=file.path(output,paste0(nm,".",ext)),lang=lang))
    if(graphics) {
      for(comp in c("conditional_curve","conditional_slopes")) for(with_boot in c(FALSE,TRUE)) {
        tag <- paste0(comp,if(with_boot) "_bootstrap" else "_point")
        obj <- if(with_boot) conditional else conditional_point
        optional(paste0(tag,".pdf"),function() {
          g <- plsSEMflow::pls_publication_plot(obj,comp,lang=lang)
          alt <- paste(label,attr(g,"pls_alt")); g <- g+ggplot2::labs(subtitle=label)
          plsSEMflow::pls_save_plot(g,file.path(output,paste0(tag,".pdf")),width=12,height=7,alt_text=alt)
        })
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE)||!rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plsSEMflow::pls_interactive_plot(obj,comp,lang=lang)$widget
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(label))
          htmlwidgets::saveWidget(w,file.path(output,paste0(tag,".html")),selfcontained=TRUE)
        })
      }
      if(scenario=="moderation") for(with_boot in c(FALSE,TRUE)) {
        tab <- if(with_boot) product$table else product_point$table
        tag <- paste0("conditional_indirect",if(with_boot) "_bootstrap" else "_point")
        title <- if(lang=="pt") "Produto indireto condicional" else "Conditional indirect product"
        note <- if(lang=="pt") "Escores fixos; intervalos marginais; sem inferência causal." else "Fixed scores; marginal intervals; no causal inference."
        build_product_plot <- function() {
          g <- ggplot2::ggplot(tab,ggplot2::aes(x=z,y=estimate))+ggplot2::geom_hline(yintercept=0,linetype=2,colour="grey50")+
            ggplot2::geom_point(colour="#0072B2",size=2)+ggplot2::labs(title=title,subtitle=label,x="WATER (score)",y=title,caption=note)+ggplot2::theme_minimal()
          ci <- tab[is.finite(tab$conf_low)&is.finite(tab$conf_high),,drop=FALSE]
          if(nrow(ci)) g <- g+ggplot2::geom_errorbar(data=ci,ggplot2::aes(ymin=conf_low,ymax=conf_high),width=.03,colour="#0072B2")
          g
        }
        optional(paste0(tag,".pdf"),function() plsSEMflow::pls_save_plot(build_product_plot(),file.path(output,paste0(tag,".pdf")),width=9,height=6,alt_text=paste(label,title,note)))
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE)||!rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plotly::ggplotly(build_product_plot())
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(paste(label,title,note)))
          htmlwidgets::saveWidget(w,file.path(output,paste0(tag,".html")),selfcontained=TRUE)
        })
      }
      for(component in c("path_diagram","effects","loadings","weights")) for(with_boot in c(FALSE,TRUE)) {
        tag <- paste0(component,if(with_boot) "_bootstrap" else "_point")
        b <- if(with_boot) boot else NULL
        optional(paste0(tag,".pdf"),function() {
          g <- if(component=="path_diagram") plsSEMflow::pls_path_diagram(fit,boot=b,lang=lang) else
            plsSEMflow::pls_publication_plot(fit,component,boot=b,lang=lang)
          alt <- paste(label, attr(g,"pls_alt"))
          g <- g + ggplot2::labs(subtitle=paste(label,baseline))
          plsSEMflow::pls_save_plot(g,file.path(output,paste0(tag,".pdf")),width=12,height=7,alt_text=alt)
        })
        optional(paste0(tag,".html"),function() {
          if(!requireNamespace("rmarkdown",quietly=TRUE) || !rmarkdown::pandoc_available()) stop("Pandoc unavailable.")
          w <- plsSEMflow::pls_interactive_plot(fit,component,boot=b,lang=lang)$widget
          w <- htmlwidgets::prependContent(w,htmltools::tags$p(paste(label,baseline)))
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
                 prediction$cautions, conditional$cautions, product$cautions, baseline, "Native score model; no latent causal or empirical claim.",
                 "Small R is a code pilot, not publication-scale inference.",
                 capture.output(sessionInfo())),file.path(output,"READ_ME.txt"),useBytes=TRUE)
  }
  result <- list(specification=z,design=design,preprocessing=prep,planning=planning,
                 fit=fit,measurement=measurement,point=point,boot=boot,structural=structural,
                 prediction=prediction,jackknife=jack,conditional_point=conditional_point,conditional=conditional,
                 conditional_product_point=product_point,conditional_product=product,tables=tables,export_status=status)
  if(!is.null(output)) saveRDS(result,file.path(output,"SIMULATED_analysis.rds"))
  if(any(status$state=="failed_or_unavailable")) warning("Optional exports failed or were unavailable; inspect export_status.csv.")
  result
}
