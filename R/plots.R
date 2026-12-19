# Publication-ready plotting ------------------------------------------------

.pls_get_boot <- function(fit, boot, R, seed, level, interval) {
  if (identical(boot,FALSE)) return(NULL)
  if (isTRUE(boot)) boot <- pls_bootstrap(fit,R=R,seed=seed,level=level,interval=interval)
  if (is.null(boot)) boot <- fit$bootstrap
  if (is.null(boot)) return(NULL)
  .pls_check_boot_reference(fit,boot)
  boot
}

#' Publication-oriented PLS-SEM plots
#'
#' Builds a ggplot figure for paths, loadings, weights, bootstrap intervals, HTMT, prediction, or R2 from a native fit.
#'
#' @param fit Fitted model.
#' @param type Plot type: paths, loadings, weights, bootstrap, htmt, prediction, or r2. Use `pls_plot_coefficients()` for moderation/nonlinear coefficient results and `pls_plot_mga()` for multigroup differences.
#' @param boot `FALSE`, `TRUE`, `NULL` (reuse attached bootstrap), or a `plssem_bootstrap` object. When `TRUE`, the plot computes user-controlled bootstrap intervals.
#' @param R Number of bootstrap replications when `boot=TRUE`.
#' @param seed Optional seed.
#' @param level Confidence level.
#' @param interval Bootstrap interval type.
#' @param file Optional output file. Vector PDF/SVG is preferred for diagrams.
#' @param width,height Figure size in inches.
#' @param dpi Raster resolution.
#' @param ... Additional plot-specific arguments.
#' @return A ggplot object. Requires the optional ggplot2 package.
#' @details Bootstrap objects must match the fitted model. Legacy plots require a native fit.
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
#'   p_paths <- pls_plot(fit, type = "paths")
#'   p_loadings <- pls_plot(fit, type = "loadings")
#' }
#' @export
pls_plot <- function(fit, type=c("paths","loadings","weights","bootstrap","htmt","prediction","r2"),
                     boot=FALSE,R=999L,seed=NULL,level=.95,interval="percentile",
                     file=NULL,width=8,height=6,dpi=600,...) {
  .pls_check_fit(fit); type<-match.arg(type); .pls_require("ggplot2","for publication-oriented plotting.")
  if(fit$engine!="native") .pls_abort("Legacy plots require native fits. Use backend tables or backend-specific plotting for other engines.")
  b<-.pls_get_boot(fit,boot,R,seed,level,interval)
  gg<-NULL
  if(type=="loadings" || type=="weights"){
    dat<-if(type=="loadings") fit$native$loadings else fit$native$weights
    names(dat)[3]<-"value"
    if(!is.null(b) && b$engine=="native"){
      ci<-b$table[b$table$component==sub("s$","",type),c("label","conf_low","conf_high")]
      dat$label<-paste(dat$construct,dat$indicator,sep=if(type=="loadings")" =~ " else " <~ ")
      dat<-merge(dat,ci,by="label",all.x=TRUE)
    }
    gg<-ggplot2::ggplot(dat,ggplot2::aes(x=stats::reorder(indicator,value),y=value))+
      ggplot2::geom_point(size=2)+ggplot2::facet_wrap(~construct,scales="free_x")+
      ggplot2::coord_flip()+ggplot2::labs(x=NULL,y=if(type=="loadings")"Outer loading" else "Outer weight")+
      ggplot2::theme_minimal(base_size=11)
    if(all(c("conf_low","conf_high")%in%names(dat))) gg<-gg+ggplot2::geom_errorbar(ggplot2::aes(ymin=conf_low,ymax=conf_high),width=.15)
  } else if(type=="r2"){
    dat<-data.frame(construct=names(fit$native$r2),R2=as.numeric(fit$native$r2));dat<-dat[is.finite(dat$R2),]
    gg<-ggplot2::ggplot(dat,ggplot2::aes(x=stats::reorder(construct,R2),y=R2))+ggplot2::geom_col()+ggplot2::coord_flip()+ggplot2::labs(x=NULL,y=expression(R^2))+ggplot2::theme_minimal(base_size=11)
  } else if(type=="htmt"){
    H<-pls_measurement_assess(fit)$htmt; if(is.null(H)) .pls_abort("HTMT requires at least two reflective constructs.")
    dat<-as.data.frame(as.table(H)); names(dat)<-c("construct1","construct2","HTMT")
    gg<-ggplot2::ggplot(dat,ggplot2::aes(construct1,construct2,fill=HTMT))+ggplot2::geom_tile()+ggplot2::geom_text(ggplot2::aes(label=sprintf("%.2f",HTMT)),size=3)+ggplot2::labs(x=NULL,y=NULL)+ggplot2::theme_minimal(base_size=11)
  } else if(type=="bootstrap"){
    if(is.null(b)) b<-pls_bootstrap(fit,R=R,seed=seed,level=level,interval=interval)
    dat<-b$table[b$table$component=="path",];gg<-ggplot2::ggplot(dat,ggplot2::aes(x=stats::reorder(label,estimate),y=estimate))+ggplot2::geom_point(size=2)+ggplot2::geom_errorbar(ggplot2::aes(ymin=conf_low,ymax=conf_high),width=.15)+ggplot2::geom_hline(yintercept=0,linetype=2)+ggplot2::coord_flip()+ggplot2::labs(x=NULL,y=paste0("Path coefficient with ",round(b$level*100),"% bootstrap CI"))+ggplot2::theme_minimal(base_size=11)
  } else if(type=="paths"){
    p<-fit$native$paths; cn<-.pls_construct_names(fit$model); n<-length(cn); angle<-seq(0,2*pi,length.out=n+1)[-(n+1)]; nodes<-data.frame(name=cn,x=cos(angle),y=sin(angle))
    p<-merge(p,nodes,by.x="from",by.y="name");names(p)[names(p)%in%c("x","y")]<-c("x0","y0");p<-merge(p,nodes,by.x="to",by.y="name");names(p)[names(p)%in%c("x","y")]<-c("x1","y1")
    p$label<-sprintf("%.2f",p$estimate)
    if(!is.null(b)&&b$engine=="native"){ci<-b$table[b$table$component=="path",]; ci$key<-sub(" -> ","__",ci$label,fixed=TRUE);p$key<-paste(p$from,p$to,sep="__");m<-match(p$key,ci$key);p$label<-.pls_ci_label(p$estimate,ci$conf_low[m],ci$conf_high[m],2)}
    gg<-ggplot2::ggplot()+ggplot2::geom_segment(data=p,ggplot2::aes(x=x0,y=y0,xend=x1,yend=y1),arrow=grid::arrow(length=grid::unit(0.15,"cm")),lineend="round")+ggplot2::geom_label(data=nodes,ggplot2::aes(x=x,y=y,label=name),size=3.5,label.size=.3)+ggplot2::geom_label(data=p,ggplot2::aes(x=(x0+x1)/2,y=(y0+y1)/2,label=label),size=2.8,label.size=0,fill="white")+ggplot2::coord_equal()+ggplot2::theme_void()+ggplot2::labs(caption=if(is.null(b))"Path coefficients" else paste0("Path coefficients with ",round(b$level*100),"% ",b$interval," bootstrap CI; R = ",b$R))
  } else if(type=="prediction"){
    pr<-pls_predict(fit,...);dat<-pr$summary;dat2<-rbind(data.frame(construct=dat$construct,method="PLS-SEM",RMSE=dat$RMSE),data.frame(construct=dat$construct,method="Linear benchmark",RMSE=dat$LM_RMSE));gg<-ggplot2::ggplot(dat2,ggplot2::aes(construct,RMSE,shape=method,group=method))+ggplot2::geom_point(position=ggplot2::position_dodge(width=.4),size=2)+ggplot2::labs(x=NULL,y="Cross-validated RMSE",shape=NULL)+ggplot2::theme_minimal(base_size=11)
  }
  if(!is.null(file)){ggplot2::ggsave(file,gg,width=width,height=height,dpi=dpi,units="in")}
  gg
}

#' Save a publication figure
#'
#' PDF and SVG use vector-capable devices; transparent layers or raster geoms may
#' still be rasterized. PNG and TIFF use the requested raster resolution.
#' @param plot ggplot object.
#' @param file Output filename.
#' @param width,height Size in inches.
#' @param dpi Raster resolution.
#' @param alt_text FALSE (default), TRUE to use the plot alternative-text attribute,
#'   or a nonempty custom string. Writes a UTF-8 sidecar with suffix .alt.txt.
#' @param background Optional background color, NULL preserves device defaults.
#' @param tiff_compression TIFF compression (lzw or none).
#' @return Output filename, invisibly. The sidecar is separate, not embedded metadata.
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
#'   f <- tempfile(fileext = ".png")
#'   pls_save_plot(pls_plot(fit, type = "paths"), f, width = 6, height = 4,
#'                 dpi = 150)
#'   file.exists(f)
#' }
#' @export
pls_save_plot <- function(plot,file,width=8,height=6,dpi=600,alt_text=FALSE,
                          background=NULL,tiff_compression=c("lzw","none")){
  .pls_require("ggplot2")
  if(!is.character(file)||length(file)!=1L||is.na(file)||!nzchar(file)) .pls_abort("file must be a nonempty filename.")
  for(v in list(width,height,dpi)) if(!is.numeric(v)||length(v)!=1L||!is.finite(v)||v<=0) .pls_abort("width, height and dpi must be positive finite numbers.")
  tiff_compression <- match.arg(tiff_compression)
  if(isTRUE(alt_text)) alt_text <- attr(plot,"pls_alt",exact=TRUE)
  if(!identical(alt_text,FALSE) && (!is.character(alt_text)||length(alt_text)!=1L||is.na(alt_text)||!nzchar(trimws(alt_text)))) .pls_abort("alt_text requires nonempty alternative text or FALSE.")
  ext <- tolower(tools::file_ext(file))
  args <- list(filename=file,plot=plot,width=width,height=height,dpi=dpi,units="in",bg=background)
  if(ext=="svg") {
    if(!capabilities("cairo")) .pls_abort("SVG export requires Cairo support in R.")
    args$device <- grDevices::svg
  } else if(ext=="pdf" && capabilities("cairo")) {
    args$device <- grDevices::cairo_pdf
  } else if(ext %in% c("tiff","tif")) {
    args$device <- "tiff"; args$compression <- tiff_compression
  }
  do.call(ggplot2::ggsave,args)
  if(!identical(alt_text,FALSE)) {
    con <- file(paste0(file,".alt.txt"),open="wb")
    on.exit(close(con),add=TRUE)
    writeLines(enc2utf8(alt_text),con=con,useBytes=TRUE)
  }
  invisible(file)
}
