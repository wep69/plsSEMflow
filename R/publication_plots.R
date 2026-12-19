#' Plot publication diagnostics and effects
#'
#' Draws only available estimates and intervals. Conditional curves distinguish
#' points outside joint support. Prediction plots facet fold-specific scores.
#' MGA is exploratory; no calibrated group significance is implied.
#' @param x Native fit or precomputed result appropriate to component.
#' @param component Effects, measurement, conditional or prediction plot type.
#' @param boot Optional matching native bootstrap for effect/loading/weight plots.
#' @param lang Label language.
#' @param digits Display digits for heatmap labels and numeric axes.
#' @param decimal_mark Point or comma; defaults to language.
#' @param repeat_id Repeat to display for observed versus predicted plots.
#' @param interpretation Include methodological notes in figure caption.
#' @param file Optional PDF, SVG, PNG or TIFF output.
#' @param width,height Dimensions in inches.
#' @param dpi Raster resolution.
#' @param palette Accessible blue/orange or monochrome palette.
#' @param base_size Base font size in points.
#' @param label_width Approximate wrap width for axis labels.
#' @return A ggplot object with original plot data and alternative text attributes.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   p <- pls_publication_plot(fit, component = "loadings", lang = "pt")
#'   p$labels$title
#' }
#' @export
pls_publication_plot <- function(x,component=c("effects","direct","indirect","total","loadings","weights",
    "htmt","htmt2","cross_loadings","conditional_curve","conditional_slopes","observed_predicted","mga"),
    boot=NULL,lang=c("en","pt"),digits=2L,decimal_mark=NULL,repeat_id=1L,interpretation=TRUE,
    file=NULL,width=9,height=6,dpi=600,palette=c("accessible","mono"),base_size=11,label_width=35L) {
  component <- match.arg(component); lang <- match.arg(lang); .pls_require("ggplot2")
  tr_plot <- function(en,pt) if(lang=="pt") pt else en
  if(!is.logical(interpretation)||length(interpretation)!=1L||is.na(interpretation)) .pls_abort("interpretation must be a logical scalar.")
  fmt_plot <- function(v) pls_format_table(data.frame(value=v),lang=lang,digits=digits,decimal_mark=decimal_mark)$display[[1]]
  fmt_plot(0)
  style <- .pls_graphics_style(match.arg(palette),base_size,label_width)
  notes <- character(); blue <- style$colors[["main"]]; orange <- style$colors[["contrast"]]
  if(component=="observed_predicted") {
    if(!is.null(boot)) .pls_abort("Prediction plot does not accept bootstrap.")
    if(!inherits(x,"plssem_prediction")||!is.data.frame(x$observations)) .pls_abort("Refit prediction with current pls_predict() to obtain held-out observations.")
    d <- x$observations
    if(length(repeat_id)!=1L||is.na(repeat_id)||!repeat_id %in% d$rep) .pls_abort("repeat_id is unavailable.")
    d <- d[d$rep==repeat_id,,drop=FALSE]
    title <- tr_plot("Held-out observed versus predicted scores","Escores observados e preditos fora da amostra")
    notes <- c(x$cautions,tr_plot("One repeat; each panel uses its own training-fold score definition.","Uma repeti\u00e7\u00e3o; cada painel usa a defini\u00e7\u00e3o de escore do respectivo treino."))
    g <- ggplot2::ggplot(d,ggplot2::aes(x=observed,y=predicted))+ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+ggplot2::geom_point(colour=blue,alpha=.75)+ggplot2::facet_grid(construct~fold)+ggplot2::coord_equal()+ggplot2::labs(x=tr_plot("Observed score","Escore observado"),y=tr_plot("Predicted score","Escore predito"))
  } else {
    d <- pls_publication_table(x,component,boot=boot,lang=lang)
    notes <- attr(d,"publication_notes")
    if(!nrow(d)) .pls_abort("No rows available for this plot.")
    if(component %in% c("htmt","htmt2","cross_loadings")) {
      if(component=="cross_loadings") {d$axis_row <- paste(d$construct,d$indicator,sep=" / "); d$value <- d$correlation} else {d$axis_row <- d$construct; d$value <- d$estimate}
      d$axis_col <- d$target; d$label <- fmt_plot(d$value)
      title <- switch(component,htmt="HTMT",htmt2="HTMT2",cross_loadings=tr_plot("Cross-loadings","Cargas cruzadas"))
      g <- ggplot2::ggplot(d,ggplot2::aes(x=axis_col,y=axis_row,fill=value))+ggplot2::geom_tile(colour="grey80")+ggplot2::geom_text(ggplot2::aes(label=label),size=3*base_size/11,colour="black")+ggplot2::labs(x=NULL,y=NULL,fill=title)+ggplot2::scale_x_discrete(labels=style$wrap)+ggplot2::scale_y_discrete(labels=style$wrap)
      # HTMT ratios are nonnegative and may exceed one; do not truncate.
      if(component=="cross_loadings") g <- g+ggplot2::scale_fill_gradient2(low=style$colors[["low"]],mid="white",high=style$colors[["high"]],midpoint=0,na.value="grey85",labels=fmt_plot) else g <- g+ggplot2::scale_fill_gradient(low="white",high=style$colors[["high"]],na.value="grey85",labels=fmt_plot)
    } else if(component %in% c("conditional_curve","conditional_slopes")) {
      title <- if(component=="conditional_curve") tr_plot("Conditional mean curve","Curva m\u00e9dia condicional") else tr_plot("Conditional slope","Inclina\u00e7\u00e3o condicional")
      d$series <- if("z" %in% names(d)) fmt_plot(d$z) else rep(tr_plot("No moderator","Sem moderador"),nrow(d))
      # Exact group IDs prevent rounded moderator labels from merging series.
      d$series_id <- if("z" %in% names(d)) match(d$z,unique(d$z)) else rep(1L,nrow(d))
      d <- d[order(d$series_id,d$x),,drop=FALSE]
      d$run <- stats::ave(as.integer(d$within_joint_support),d$series_id,FUN=function(v)cumsum(c(TRUE,diff(v)!=0)))
      d$line_id <- interaction(d$series_id,d$run,drop=TRUE)
      supported <- d[d$within_joint_support %in% TRUE,,drop=FALSE]
      # Split interval runs as well, so missing intervals are not bridged.
      supported$ci_ok <- is.finite(supported$conf_low)&is.finite(supported$conf_high)
      supported$ci_run <- if(nrow(supported)) stats::ave(as.integer(supported$ci_ok),supported$line_id,FUN=function(v)cumsum(c(TRUE,diff(v)!=0))) else integer()
      supported$ci_id <- interaction(supported$line_id,supported$ci_run,drop=TRUE)
      g <- ggplot2::ggplot(d,ggplot2::aes(x=x,y=estimate))+ggplot2::geom_ribbon(data=supported[supported$ci_ok,,drop=FALSE],ggplot2::aes(ymin=conf_low,ymax=conf_high,group=ci_id),fill=style$colors[["light"]],alpha=.45)+ggplot2::geom_line(data=supported,ggplot2::aes(group=line_id),colour=blue)+ggplot2::geom_point(data=supported,colour=blue,size=.9)+ggplot2::geom_point(data=d[!d$within_joint_support,,drop=FALSE],shape=4,colour=orange)+ggplot2::labs(x=x$settings$predictor,y=title)
      if("z" %in% names(d)) { d$series <- paste0(x$settings$moderator," = ",d$series," (",d$series_id,")"); supported$series <- d$series[match(paste(supported$series_id,supported$x),paste(d$series_id,d$x))]; g <- ggplot2::ggplot(d,ggplot2::aes(x=x,y=estimate))+ggplot2::geom_ribbon(data=supported[supported$ci_ok,,drop=FALSE],ggplot2::aes(ymin=conf_low,ymax=conf_high,group=ci_id),fill=style$colors[["light"]],alpha=.45)+ggplot2::geom_line(data=supported,ggplot2::aes(group=line_id),colour=blue)+ggplot2::geom_point(data=supported,colour=blue,size=.9)+ggplot2::geom_point(data=d[!d$within_joint_support,,drop=FALSE],shape=4,colour=orange)+ggplot2::facet_wrap(~series)+ggplot2::labs(x=x$settings$predictor,y=title) }
      notes <- c(notes,tr_plot("Crosses mark points outside joint support; intervals are pointwise.","Cruzes indicam pontos fora do suporte conjunto; intervalos pontuais."))
    } else {
      if(component %in% c("loadings","weights")) {d$estimate <- d[[if(component=="loadings") "loading" else "weight"]]; d$axis_row <- paste(d$construct,d$indicator,sep=" / ")} else if(component=="mga") {d$estimate <- d$difference;d$axis_row <- d$path} else {
        kind <- c(direct=tr_plot("Direct","Direto"),specific_indirect=tr_plot("Specific indirect","Indireto espec\u00edfico"),total_indirect=tr_plot("Total indirect","Indireto agregado"),total=tr_plot("Total","Total"))
        d$axis_row <- paste(unname(kind[d$effect]),ifelse(nzchar(d$path),d$path,paste(d$from,d$to,sep=" -> ")),sep=" / ")
      }
      title <- switch(component,loadings=tr_plot("Outer loadings","Cargas externas"),weights=tr_plot("Outer weights","Pesos externos"),mga=tr_plot("Exploratory group differences","Diferen\u00e7as explorat\u00f3rias entre grupos"),tr_plot("Structural effects","Efeitos estruturais"))
      d$axis_row <- factor(make.unique(as.character(d$axis_row)),levels=rev(make.unique(as.character(d$axis_row))))
      if(!any(is.finite(d$estimate))) .pls_abort("No finite estimates to plot.")
      g <- ggplot2::ggplot(d,ggplot2::aes(x=axis_row,y=estimate))+ggplot2::geom_hline(yintercept=0,linetype=2,colour="grey50")
      if(component %in% c("loadings","weights")) g <- g+ggplot2::geom_segment(ggplot2::aes(xend=axis_row,yend=0),colour="grey70",na.rm=TRUE)
      if(all(c("conf_low","conf_high") %in% names(d))) g <- g+ggplot2::geom_errorbar(data=d[is.finite(d$conf_low)&is.finite(d$conf_high),,drop=FALSE],ggplot2::aes(ymin=conf_low,ymax=conf_high),width=.2,colour=blue)
      g <- g+ggplot2::geom_point(colour=blue,size=2,na.rm=TRUE)+ggplot2::coord_flip()+ggplot2::scale_x_discrete(labels=style$wrap)+ggplot2::labs(x=NULL,y=tr_plot("Estimate","Estimativa"))
    }
  }
  if(component=="observed_predicted" || component %in% c("conditional_curve","conditional_slopes")) g <- g+ggplot2::scale_x_continuous(labels=fmt_plot)
  if(!component %in% c("htmt","htmt2","cross_loadings")) g <- g+ggplot2::scale_y_continuous(labels=fmt_plot)
  # Always retain essential scope warnings; optional interpretation controls detail.
  essential <- if(component=="mga") tr_plot("Exploratory; invariance not established.","Explorat\u00f3rio; invari\u00e2ncia n\u00e3o estabelecida.") else if(component %in% c("conditional_curve","conditional_slopes")) tr_plot("Fixed scores; crosses indicate unsupported points; intervals pointwise.","Escores fixos; cruzes sem suporte; intervalos pontuais.") else if(component=="observed_predicted") tr_plot("Fold-specific construct scores; not indicator-level PLSpredict.","Escores espec\u00edficos por parti\u00e7\u00e3o; n\u00e3o \u00e9 PLSpredict de indicadores.") else tr_plot("Unavailable intervals are omitted; no causal inference.","Intervalos indispon\u00edveis omitidos; sem infer\u00eancia causal.")
  cap <- paste(c(essential,if(interpretation) notes),collapse=" ")
  g <- g+ggplot2::theme_minimal(base_size=base_size)+ggplot2::theme(plot.caption=ggplot2::element_text(hjust=0))+ggplot2::labs(title=title,caption=paste(strwrap(cap,width=105),collapse="\n"))
  finite <- if("estimate" %in% names(d)) d$estimate else if("value" %in% names(d)) d$value else d$predicted
  finite <- finite[is.finite(finite)]
  range_note <- if(length(finite)) paste(tr_plot("Displayed finite values range:","Amplitude dos valores finitos exibidos:"),paste(fmt_plot(range(finite)),collapse=tr_plot(" to "," a "))) else tr_plot("No finite values.","Sem valores finitos.")
  g <- .pls_graphics_alt(g,paste(title,nrow(d),tr_plot("rows.","linhas."),range_note,tr_plot("See source table for numerical values.","Consulte a tabela fonte para valores num\u00e9ricos."),essential))
  attr(g,"pls_plot_data") <- d
  if(!is.null(file)) pls_save_plot(g,file,width=width,height=height,dpi=dpi)
  g
}
