#' Draw a native structural and measurement path diagram
#'
#' A deterministic layered layout with indicator loadings or weights and R2.
#' Intervals come from a provenance-checked publication table, not recomputed.
#' @param fit Converged native fit.
#' @param boot Optional bootstrap object from this fit.
#' @param indicators Include indicator nodes and measurement arrows.
#' @param lang Label language.
#' @param digits Display precision.
#' @param decimal_mark Decimal mark, defaults to language.
#' @param file Optional PDF, SVG, PNG or TIFF filename.
#' @param width,height Figure dimensions in inches.
#' @param dpi Raster resolution.
#' @param palette Accessible blue/orange or monochrome palette.
#' @param base_size Base font size in points.
#' @param label_width Approximate wrap width for node labels.
#' @param layer_gap Horizontal distance between graph layers.
#' @param repel_labels Use optional ggrepel to separate structural coefficient labels (not nodes).
#' @return A ggplot object. Diagram layout and alt text are stored as attributes.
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
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   diagram <- pls_path_diagram(fit, boot = boot, lang = "pt")
#'   diagram$labels$title
#' }
#' @export
pls_path_diagram <- function(fit,boot=NULL,indicators=TRUE,lang=c("en","pt"),digits=2L,
                             decimal_mark=NULL,file=NULL,width=10,height=7,dpi=600,palette=c("accessible","mono"),
                             base_size=11,label_width=22L,layer_gap=5,repel_labels=FALSE) {
  lang <- match.arg(lang); .pls_require("ggplot2")
  style <- .pls_graphics_style(match.arg(palette),base_size,label_width)
  if(!is.numeric(layer_gap)||length(layer_gap)!=1L||!is.finite(layer_gap)||layer_gap<3) .pls_abort("layer_gap must be at least 3.")
  if(!is.logical(repel_labels)||length(repel_labels)!=1L||is.na(repel_labels)) .pls_abort("repel_labels must be TRUE or FALSE.")
  if(repel_labels) .pls_require("ggrepel")
  if(!is.logical(indicators)||length(indicators)!=1L||is.na(indicators)) .pls_abort("indicators must be TRUE or FALSE.")
  p <- pls_publication_table(fit,"paths",boot=boot,lang=lang)
  fmt_diagram <- function(x) pls_format_table(data.frame(value=x),lang=lang,digits=digits,decimal_mark=decimal_mark)$display[[1]]
  cs <- fit$model$measurement$constructs; cn <- vapply(cs,`[[`,character(1),"name")
  depth <- stats::setNames(rep(0L,length(cn)),cn)
  for(i in seq_along(cn)) for(j in seq_len(nrow(p))) depth[p$to[j]] <- max(depth[p$to[j]],depth[p$from[j]]+1L)
  if(any(depth>=length(cn))) .pls_abort("Diagram requires an acyclic model.")
  nodes <- data.frame(name=cn,x=as.numeric(depth)*layer_gap,y=0,label=style$wrap(cn))
  for(d in unique(depth)) {
    ii <- which(depth==d); cursor <- 0
    for(j in ii) {nodes$y[j] <- -cursor; cursor <- cursor+max(3,if(indicators) length(cs[[j]]$indicators)*.65+2 else 3)}
  }
  r2 <- fit$native$r2; vals <- unname(r2[cn]); ok <- is.finite(vals)
  nodes$label[ok] <- paste0(nodes$label[ok],"\nR\u00b2 = ",fmt_diagram(vals[ok]))
  ix <- match(p$from,cn); iy <- match(p$to,cn)
  p$x0 <- nodes$x[ix]+.9; p$x1 <- nodes$x[iy]-.9; p$y0 <- nodes$y[ix]; p$y1 <- nodes$y[iy]
  p$label <- fmt_diagram(p$estimate); has <- is.finite(p$conf_low)&is.finite(p$conf_high)
  p$label[has] <- paste0(p$label[has]," [",fmt_diagram(p$conf_low[has]),"; ",fmt_diagram(p$conf_high[has]),"]")
  if(!is.null(boot)) p$label[!has] <- paste0(p$label[!has]," [NA]")
  p$label_x <- (p$x0+p$x1)/2; p$label_y <- (p$y0+p$y1)/2+.22
  p$path_sign <- ifelse(p$estimate<0,"negative","nonnegative")
  mn <- data.frame(); me <- data.frame()
  if(indicators) for(j in seq_along(cs)) {
    z <- cs[[j]]; reflect <- identical(z$type,"reflective")
    tab <- if(reflect) fit$native$loadings else fit$native$weights
    tab <- tab[tab$construct==z$name,,drop=FALSE]; inds <- as.character(tab$indicator)
    if(!length(inds)) next
    xy <- data.frame(name=inds,x=nodes$x[j]+.6,y=nodes$y[j]-1-seq_along(inds)*.65)
    xy$label <- style$wrap(xy$name); mn <- rbind(mn,xy)
    val <- tab[[if(reflect) "loading" else "weight"]]
    # Separate indicator links from structural arrows; direction encodes measurement type.
    e <- data.frame(x0=nodes$x[j]-.65,y0=nodes$y[j]-.25,x1=xy$x-.55,y1=xy$y,label=fmt_diagram(val))
    if(!reflect) {a<-e$x0;b<-e$y0;e$x0<-e$x1;e$y0<-e$y1;e$x1<-a;e$y1<-b}
    e$label_x <- (e$x0+e$x1)/2-.25; e$label_y <- (e$y0+e$y1)/2
    me <- rbind(me,e)
  }
  title <- if(lang=="pt") "Modelo estrutural e de medi\u00e7\u00e3o" else "Structural and measurement model"
  cap <- c(if(lang=="pt") "Coeficientes estruturais; cargas reflexivas e pesos dos demais construtos (pontuais)." else "Structural coefficients; reflective loadings and other construct weights (point estimates).",attr(p,"publication_notes"))
  ar <- grid::arrow(length=grid::unit(.12,"inches"),type="closed")
  g <- ggplot2::ggplot()+ggplot2::geom_segment(data=p,ggplot2::aes(x=x0,y=y0,xend=x1,yend=y1,linetype=path_sign),arrow=ar,colour=style$colors[["main"]])+ggplot2::scale_linetype_manual(values=c(negative="dashed",nonnegative="solid"),guide="none")
  if(nrow(me)) g <- g+ggplot2::geom_segment(data=me,ggplot2::aes(x=x0,y=y0,xend=x1,yend=y1),arrow=ar,colour="#666666")+ggplot2::geom_text(data=me,ggplot2::aes(x=label_x,y=label_y,label=label),size=2.6)+ggplot2::geom_label(data=mn,ggplot2::aes(x=x,y=y,label=label),size=3,fill="white")
  cap <- c(cap,if(lang=="pt") "Linhas tracejadas indicam coeficientes negativos, n\u00e3o signific\u00e2ncia." else "Dashed paths denote negative coefficients, not significance.")
  if(nrow(p)>12L || any(nchar(cn)>label_width)) cap <- c(cap,if(lang=="pt") "Inspecione sobreposi\u00e7\u00f5es; ajuste dimens\u00f5es e espa\u00e7amento." else "Inspect overlap; adjust figure size and spacing.")
  g <- g+ggplot2::geom_label(data=nodes,ggplot2::aes(x=x,y=y,label=label),fill=style$colors[["node"]],size=3.6*base_size/11)
  if(repel_labels) g <- g+ggrepel::geom_label_repel(data=p,ggplot2::aes(x=label_x,y=label_y,label=label),size=3*base_size/11,fill="white",seed=1,max.overlaps=Inf,segment.colour="grey60") else g <- g+ggplot2::geom_label(data=p,ggplot2::aes(x=label_x,y=label_y,label=label),size=3*base_size/11,fill="white")
  g <- g+ggplot2::coord_cartesian(clip="off")+ggplot2::theme_void(base_size=base_size)+ggplot2::theme(plot.margin=ggplot2::margin(15,25,15,25))+ggplot2::labs(title=title,caption=paste(strwrap(paste(cap,collapse=" "),width=100),collapse="\n"))
  g <- .pls_graphics_alt(g,paste(title,paste(p$from,p$to,p$label,collapse="; "),paste(nodes$label,collapse="; "),if(lang=="pt") "Consulte a tabela de medi\u00e7\u00e3o para cargas e pesos." else "See measurement table for loadings and weights."))
  attr(g,"pls_layout") <- list(nodes=nodes,paths=p,indicators=mn,measurement=me)
  if(!is.null(file)) pls_save_plot(g,file,width=width,height=height,dpi=dpi)
  g
}
