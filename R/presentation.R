#' Present a native PLS path diagram in progressive teaching stages
#'
#' Reveals construct names, measurement links, structural coefficients and R2,
#' then matching bootstrap intervals when supplied. All stages use one layout
#' and the original fit. No refitting or new inference is performed. HTML uses
#' keyboard-operable disclosure sections with embedded PNGs and textual
#' alternatives, not autoplay. PowerPoint contains one slide per stage, with
#' editable DrawingML primitives, not native animation or linked model objects.
#' @param fit Converged native fit.
#' @param boot Optional matching bootstrap object.
#' @param lang Language of presentation.
#' @param digits Display precision.
#' @param palette Accessible or monochrome palette.
#' @param html_file Optional self-contained HTML filename.
#' @param pptx_file Optional PowerPoint filename.
#' @param overwrite Allow replacing existing files.
#' @param width,height HTML graphic dimensions in inches.
#' @param decimal_mark Decimal point or comma; defaults to lang. Display only.
#' @return List of stage plots, stage descriptions, original layout, complete static diagram and output paths.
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
#'   pres <- pls_present_model(fit, boot = boot, lang = "pt",
#'                             html_file = tempfile(fileext = ".html"))
#'   pres$stages[, c("stage", "title")]
#' }
#' # Editable PowerPoint export needs the optional officer and rvg packages:
#' if (requireNamespace("officer", quietly = TRUE) &&
#'     requireNamespace("rvg", quietly = TRUE)) {
#'   pls_present_model(fit, boot = boot,
#'                     pptx_file = tempfile(fileext = ".pptx"))
#' }
#' @export
pls_present_model <- function(fit, boot=NULL, lang=c("en","pt"), digits=3L,
                              palette=c("accessible","mono"), html_file=NULL,
                              pptx_file=NULL, overwrite=FALSE, width=10, height=7, decimal_mark=NULL) {
  lang <- match.arg(lang); palette <- match.arg(palette)
  .pls_require("ggplot2")
  if(!is.logical(overwrite)||length(overwrite)!=1L||is.na(overwrite)) .pls_abort("overwrite must be TRUE or FALSE.")
  for(v in list(width,height)) if(!is.numeric(v)||length(v)!=1L||!is.finite(v)||v<=0) .pls_abort("width and height must be positive finite numbers.")
  paths_out <- list(html=html_file,pptx=pptx_file)
  for(ext in names(paths_out)) {
    f <- paths_out[[ext]]
    if(is.null(f)) next
    if(!is.character(f)||length(f)!=1L||is.na(f)||!grepl(paste0("\\.",ext,"$"),f,ignore.case=TRUE)) .pls_abort("Expected a .",ext," filename.")
    if(!dir.exists(dirname(f))||dir.exists(f)) .pls_abort("Invalid output directory or filename.")
    if(file.exists(f)&&!overwrite) .pls_abort("Output file already exists.")
  }
  if(!is.null(html_file)) { .pls_require("htmltools"); .pls_require("base64enc") }
  if(!is.null(pptx_file)) { .pls_require("officer"); .pls_require("rvg") }
  present_tr <- function(en,pt) if(lang=="pt") pt else en
  present_fmt <- function(v) pls_format_table(data.frame(v=v),lang=lang,digits=digits,decimal_mark=decimal_mark)$display[[1]]
  full <- pls_path_diagram(fit,boot=boot,indicators=TRUE,lang=lang,digits=digits,decimal_mark=decimal_mark,palette=palette)
  d <- attr(full,"pls_layout"); p <- d$paths; n <- d$nodes; m <- d$measurement; ind <- d$indicators
  style <- .pls_graphics_style(palette,11,22)
  plain <- n; plain$label <- style$wrap(n$name)
  # Fixed viewport across stages, including not-yet-revealed indicators.
  xr <- range(c(n$x,p$x0,p$x1,ind$x,m$x0,m$x1),finite=TRUE)+c(-1.8,1.8)
  yr <- range(c(n$y,p$y0,p$y1,ind$y,m$y0,m$y1),finite=TRUE)+c(-1.2,1.2)
  titles <- c(present_tr("1. Constructs","1. Construtos"),present_tr("2. Measurement","2. Medi\u00e7\u00e3o"),present_tr("3. Structural estimates","3. Estimativas estruturais"))
  notes <- c(present_tr("Construct names only. Scientific specification precedes interpretation.","Somente nomes dos construtos. A especifica\u00e7\u00e3o cient\u00edfica precede a interpreta\u00e7\u00e3o."),
    present_tr("Reflective loadings and other construct weights are point estimates; assess measurement before interpreting paths.","Cargas reflexivas e pesos dos demais construtos s\u00e3o estimativas pontuais; avalie a medi\u00e7\u00e3o antes dos caminhos."),
    present_tr("Point coefficients and R2; dashed structural lines denote negative coefficients, not significance. Associations do not establish causality.","Coeficientes pontuais e R\u00b2; linhas estruturais tracejadas indicam coeficientes negativos, n\u00e3o signific\u00e2ncia. Associa\u00e7\u00f5es n\u00e3o estabelecem causalidade."))
  notes[3] <- paste(notes[3],present_tr("Small samples and dependent observations can yield unstable estimates; check independent experimental units.","Amostras pequenas e observa\u00e7\u00f5es dependentes podem gerar estimativas inst\u00e1veis; verifique as unidades experimentais independentes."))
  if(!is.null(boot)) {
    titles <- c(titles,present_tr("4. Bootstrap uncertainty","4. Incerteza bootstrap"))
    notes <- c(notes,paste(present_tr("Marginal intervals, not adjusted tests. NA means unavailable. Measurement links remain point estimates.","Intervalos marginais, n\u00e3o testes ajustados. NA indica indisponibilidade. A medi\u00e7\u00e3o permanece pontual."),paste(attr(p,"publication_notes"),collapse=" ")))
  }
  ar <- grid::arrow(length=grid::unit(.12,"inches"),type="closed")
  plots <- vector("list",length(titles)); alts <- character(length(titles))
  cs <- fit$model$measurement$constructs
  measurement_text <- vapply(cs,function(z) {
    reflect <- identical(z$type,"reflective")
    tab <- if(reflect) fit$native$loadings else fit$native$weights
    tab <- tab[tab$construct==z$name,,drop=FALSE]
    paste(z$name, present_tr(if(reflect) "loadings" else "weights",if(reflect) "cargas" else "pesos"),paste(paste(tab$indicator,present_fmt(tab[[if(reflect) "loading" else "weight"]]),sep=" = "),collapse="; "),sep=": ")
  },character(1))
  for(i in seq_along(titles)) {
    g <- ggplot2::ggplot()
    if(i>=3L && nrow(p)) g <- g+ggplot2::geom_segment(data=p,ggplot2::aes(x=x0,y=y0,xend=x1,yend=y1,linetype=path_sign),arrow=ar,colour=style$colors[["main"]])+ggplot2::scale_linetype_manual(values=c(negative="dashed",nonnegative="solid"),guide="none")
    if(i>=2L && nrow(m)) g <- g+ggplot2::geom_segment(data=m,ggplot2::aes(x=x0,y=y0,xend=x1,yend=y1),arrow=ar,colour="#666666")+ggplot2::geom_text(data=m,ggplot2::aes(x=label_x,y=label_y,label=label),size=2.6)+ggplot2::geom_label(data=ind,ggplot2::aes(x=x,y=y,label=label),size=3,fill="white")
    shown <- if(i>=3L) n else plain
    g <- g+ggplot2::geom_label(data=shown,ggplot2::aes(x=x,y=y,label=label),fill=style$colors[["node"]],size=3.6)
    labels <- if(i==4L) p$label else present_fmt(p$estimate)
    if(i>=3L && nrow(p)) {
      pp <- p; pp$label <- labels
      g <- g+ggplot2::geom_label(data=pp,ggplot2::aes(x=label_x,y=label_y,label=label),size=3,fill="white")
    }
    g <- g+ggplot2::coord_cartesian(xlim=xr,ylim=yr,clip="off")+ggplot2::theme_void(base_size=11)+ggplot2::theme(plot.margin=ggplot2::margin(15,25,15,25),plot.background=ggplot2::element_rect(fill="white",colour=NA))+ggplot2::labs(title=titles[i],caption=paste(strwrap(notes[i],width=95),collapse="\n"))
    alts[i] <- paste(c(titles[i],shown$label,if(i>=2L) measurement_text,if(i>=3L && nrow(p)) paste(p$from,p$to,labels,sep=" / "),notes[i]),collapse="; ")
    plots[[i]] <- .pls_graphics_alt(g,alts[i])
  }
  names(plots) <- c("constructs","measurement","structural",if(!is.null(boot)) "uncertainty")
  stages <- data.frame(stage=names(plots),title=titles,description=notes,alt=alts,stringsAsFactors=FALSE)
  # Render to temporary files first. Export only requested formats.
  tmpdir <- NULL
  if(!is.null(html_file)||!is.null(pptx_file)) {
    tmpdir <- tempfile("pls-presentation-")
    if(!dir.create(tmpdir)) .pls_abort("Could not create temporary export directory.")
    on.exit(unlink(tmpdir,recursive=TRUE),add=TRUE)
  }
  if(!is.null(html_file)) {
    sections <- lapply(seq_along(plots),function(i) {
      img <- file.path(tmpdir,paste0(i,".png"))
      ggplot2::ggsave(img,plot=plots[[i]],width=width,height=height,units="in",dpi=144,bg="white",device="png",limitsize=TRUE)
      htmltools::tags$details(open=if(i==1L) "open" else NULL,
        htmltools::tags$summary(titles[i]),htmltools::tags$p(notes[i]),
        htmltools::tags$img(src=base64enc::dataURI(file=img,mime="image/png"),alt=titles[i],style="max-width:100%;height:auto"),
        htmltools::tags$p(alts[i]))
    })
    ttl <- present_tr("Progressive PLS model presentation","Apresenta\u00e7\u00e3o progressiva do modelo PLS")
    doc <- htmltools::tags$html(lang=lang,htmltools::tags$head(htmltools::tags$meta(charset="utf-8"),htmltools::tags$meta(name="viewport",content="width=device-width, initial-scale=1"),htmltools::tags$title(ttl),htmltools::tags$style("body{font-family:system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;line-height:1.5}summary{cursor:pointer;font-weight:600;padding:.7rem}details{border:1px solid #aaa;margin:1rem 0;padding:.5rem}summary:focus-visible{outline:3px solid #0072B2}")),
      htmltools::tags$body(htmltools::tags$h1(ttl),htmltools::tags$p(present_tr("Open each stage in order. The displayed data are included in this file; review confidentiality before sharing.","Abra cada etapa na ordem indicada. Os dados exibidos est\u00e3o neste arquivo; revise a confidencialidade antes de compartilhar.")),htmltools::tagList(sections)))
    writeLines(enc2utf8(c("<!DOCTYPE html>",htmltools::renderTags(doc)$html)),file.path(tmpdir,"output.html"),useBytes=TRUE)
  }
  if(!is.null(pptx_file)) {
    ppt <- officer::read_pptx()
    ls <- officer::layout_summary(ppt); blank <- which(ls$layout=="Blank")
    if(!length(blank)) .pls_abort("Default PowerPoint template has no Blank layout.")
    for(i in seq_along(plots)) {
      ppt <- officer::add_slide(ppt,layout=ls$layout[blank[1]],master=ls$master[blank[1]])
      ppt <- officer::ph_with(ppt,rvg::dml(ggobj=plots[[i]],editable=TRUE,bg="white"),location=officer::ph_location_fullsize())
    }
    print(ppt,target=file.path(tmpdir,"output.pptx"))
  }
  for(ext in names(paths_out)) if(!is.null(paths_out[[ext]])&&!file.copy(file.path(tmpdir,paste0("output.",ext)),paths_out[[ext]],overwrite=overwrite)) .pls_abort("Could not write ",ext," output.")
  list(plots=plots,stages=stages,layout=d,static=full,files=paths_out)
}
