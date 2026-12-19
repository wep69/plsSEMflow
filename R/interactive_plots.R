# Escape labels before passing them to Plotly's HTML-capable text fields.
.pls_interactive_escape <- function(x) as.character(htmltools::htmlEscape(as.character(x)))

.pls_interactive_hover <- function(d, label, lang, digits, intervals=TRUE, decimal_mark=NULL) {
  translate_hover <- function(en,pt) if(lang=="pt") pt else en
  format_hover <- function(v) pls_format_table(data.frame(v=v),lang=lang,digits=digits,decimal_mark=decimal_mark)$display[[1]]
  e <- .pls_interactive_escape
  out <- paste0(e(label),"<br>",translate_hover("Estimate", "Estimativa"),": ",e(format_hover(d$estimate)))
  if(intervals && all(c("conf_low","conf_high") %in% names(d))) {
    ok <- is.finite(d$conf_low)&is.finite(d$conf_high)
    out <- paste0(out,"<br>",translate_hover("Interval", "Intervalo"),": ",ifelse(ok,paste0("[",e(format_hover(d$conf_low)),"; ",e(format_hover(d$conf_high)),"]"),translate_hover("Unavailable","Indispon\u00edvel")))
    if("CI_method" %in% names(d)) out <- paste0(out,"<br>",translate_hover("Method", "M\u00e9todo"),": ",e(d$CI_method))
    if("valid_fraction" %in% names(d)) out <- paste0(out,"<br>",translate_hover("Valid draw fraction", "Fra\u00e7\u00e3o de r\u00e9plicas v\u00e1lidas"),": ",e(format_hover(d$valid_fraction)))
  }
  if(intervals && "interpretation" %in% names(d)) out <- paste0(out,"<br>",e(d$interpretation))
  out
}

.pls_interactive_menu <- function(p, point, full, lang) {
  translate_menu <- function(en,pt) if(lang=="pt") pt else en
  plotly::layout(p,updatemenus=list(list(type="buttons",direction="right",x=0,y=1.14,xanchor="left",active=1L,
    buttons=list(list(label=translate_menu("Point estimates","Estimativas pontuais"),method="restyle",args=list("visible",as.list(point))),
                 list(label=translate_menu("Bootstrap intervals","Intervalos bootstrap"),method="restyle",args=list("visible",as.list(full)))))))
}

#' Interactive publication graphics with static alternative
#'
#' Uses existing publication graphics and their data without refitting. Path
#' diagrams and effect/loading/weight plots have explicit point/interval
#' controls when finite intervals exist. Interval exclusion of zero is a
#' marginal diagnostic, not a multiplicity-adjusted significance claim.
#' Other components use ggplotly conversion and retain the static alternative.
#' HTML files contain displayed data; review disclosure before sharing.
#' @param x Native fit or result object as for pls_publication_plot.
#' @param component Path diagram or supported publication plot component.
#' @param boot Matching bootstrap for supported fit-based components.
#' @param lang Language of labels and notes.
#' @param digits Display precision.
#' @param palette Accessible or monochrome palette.
#' @param indicators Include measurement links in the path diagram.
#' @param repeat_id Repeat for the held-out prediction plot.
#' @param file Optional self-contained HTML file, requiring Pandoc.
#' @param overwrite Allow replacement of an existing HTML file.
#' @param decimal_mark Decimal point or comma; defaults to lang. Display only.
#' @return List containing widget, static ggplot, plotted data, alternative text,
#'   and a logical interval_toggle flag. Print the widget element to view.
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
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("plotly", quietly = TRUE)) {
#'   ip <- pls_interactive_plot(fit, component = "effects", boot = boot,
#'                              lang = "pt")
#'   ip$alt
#' }
#' @export
pls_interactive_plot <- function(x, component=c("path_diagram","effects","direct","indirect","total",
    "loadings","weights","htmt","htmt2","cross_loadings","conditional_curve","conditional_slopes",
    "observed_predicted","mga"),boot=NULL,lang=c("en","pt"),digits=3L,
    palette=c("accessible","mono"),indicators=TRUE,repeat_id=1L,file=NULL,overwrite=FALSE,decimal_mark=NULL) {
  component <- match.arg(component); lang <- match.arg(lang); palette <- match.arg(palette)
  .pls_require("plotly"); .pls_require("htmlwidgets"); .pls_require("htmltools")
  translate_widget <- function(en,pt) if(lang=="pt") pt else en
  e <- .pls_interactive_escape
  format_widget <- function(v) pls_format_table(data.frame(v=v),lang=lang,digits=digits,decimal_mark=decimal_mark)$display[[1]]
  format_widget(0)
  if(!is.logical(overwrite)||length(overwrite)!=1L||is.na(overwrite)) .pls_abort("overwrite must be TRUE or FALSE.")
  if(!is.null(file)) {
    if(!is.character(file)||length(file)!=1L||is.na(file)||!grepl("\\.html$",file,ignore.case=TRUE)) .pls_abort("file must be an HTML filename.")
    if(!dir.exists(dirname(file))) .pls_abort("Output directory does not exist.")
    if(file.exists(file)&&!overwrite) .pls_abort("Output file already exists.")
    .pls_require("rmarkdown")
    if(!rmarkdown::pandoc_available()) .pls_abort("Pandoc is required for self-contained HTML export; the widget can be viewed without file export.")
  }
  style <- .pls_graphics_style(palette,11,35)
  blue <- style$colors[["main"]]; orange <- style$colors[["contrast"]]
  toggle <- FALSE
  if(component=="path_diagram") {
    g <- pls_path_diagram(x,boot=boot,indicators=indicators,lang=lang,digits=digits,decimal_mark=decimal_mark,palette=palette)
    d <- attr(g,"pls_layout"); p <- d$paths
    good <- is.finite(p$conf_low)&is.finite(p$conf_high)
    excludes <- good & (p$conf_low>0 | p$conf_high<0)
    # Arrows are layout annotations: the coefficient labels are independently switchable traces.
    arrows <- lapply(seq_len(nrow(p)),function(i) list(x=p$x1[i],y=p$y1[i],ax=p$x0[i],ay=p$y0[i],
      xref="x",yref="y",axref="x",ayref="y",text="",showarrow=TRUE,arrowhead=2,arrowcolor=blue,arrowwidth=1.4))
    if(nrow(d$measurement)) {
      m <- d$measurement
      arrows <- c(arrows,lapply(seq_len(nrow(m)),function(i) list(x=m$x1[i],y=m$y1[i],ax=m$x0[i],ay=m$y0[i],
        xref="x",yref="y",axref="x",ayref="y",text=e(m$label[i]),showarrow=TRUE,arrowhead=2,arrowcolor="#777777",font=list(size=10))))
    }
    w <- plotly::plot_ly()
    w <- plotly::add_trace(w,x=d$nodes$x,y=d$nodes$y,text=e(d$nodes$label),type="scatter",mode="markers+text",
      textposition="top center",marker=list(size=14,color=blue,symbol="square"),hoverinfo="text",showlegend=FALSE,inherit=FALSE)
    if(nrow(d$indicators)) w <- plotly::add_trace(w,x=d$indicators$x,y=d$indicators$y,text=e(d$indicators$label),type="scatter",mode="markers+text",textposition="bottom right",marker=list(size=7,color="#666666"),hoverinfo="text",showlegend=FALSE,inherit=FALSE)
    nbase <- 1L + as.integer(nrow(d$indicators)>0L)
    labs <- paste(p$from,p$to,sep=" -> ")
    toggle <- any(good)
    w <- plotly::add_trace(w,x=p$label_x,y=p$label_y,text=e(format_widget(p$estimate)),hovertext=.pls_interactive_hover(p,labs,lang,digits,FALSE,decimal_mark),
      type="scatter",mode="markers+text",textposition="top center",marker=list(size=7,color=blue),hoverinfo="text",showlegend=FALSE,visible=!toggle,inherit=FALSE)
    if(toggle) {
      w <- plotly::add_trace(w,x=p$label_x,y=p$label_y,text=e(p$label),hovertext=.pls_interactive_hover(p,labs,lang,digits,decimal_mark=decimal_mark),
        type="scatter",mode="markers+text",textposition="top center",marker=list(size=9,color=ifelse(excludes,orange,blue),symbol=ifelse(excludes,"diamond","circle")),hoverinfo="text",showlegend=FALSE,inherit=FALSE)
      w <- .pls_interactive_menu(w,c(rep(TRUE,nbase),TRUE,FALSE),c(rep(TRUE,nbase),FALSE,TRUE),lang)
    }
    w <- plotly::layout(w,annotations=arrows,xaxis=list(visible=FALSE),yaxis=list(visible=FALSE),margin=list(t=105,b=35,l=35,r=35),title=list(text=e(g$labels$title),y=.98))
    # The static plot retains sign-specific line types; interactive arrows do not imply significance.
  } else {
    g <- pls_publication_plot(x,component=component,boot=boot,lang=lang,digits=digits,decimal_mark=decimal_mark,palette=palette,repeat_id=repeat_id)
    d <- attr(g,"pls_plot_data")
    if(component %in% c("effects","direct","indirect","total","loadings","weights")) {
      good <- if(all(c("conf_low","conf_high") %in% names(d))) is.finite(d$conf_low)&is.finite(d$conf_high)&is.finite(d$estimate) else rep(FALSE,nrow(d))
      toggle <- any(good); label <- as.character(d$axis_row); y <- seq_len(nrow(d))
      w <- plotly::plot_ly()
      w <- plotly::add_trace(w,x=d$estimate,y=y,type="scatter",mode="markers",text=.pls_interactive_hover(d,label,lang,digits,FALSE,decimal_mark),hoverinfo="text",marker=list(color=blue,size=8),showlegend=FALSE,visible=!toggle,inherit=FALSE)
      if(toggle) {
        # Draw interval endpoints directly; basic/BCa limits need not bracket the point estimate.
        xx <- as.vector(rbind(d$conf_low[good],d$conf_high[good],NA_real_)); yy <- as.vector(rbind(y[good],y[good],NA_real_))
        w <- plotly::add_trace(w,x=xx,y=yy,type="scatter",mode="lines",line=list(color=blue,width=2),hoverinfo="skip",showlegend=FALSE,inherit=FALSE)
        excludes <- good & (d$conf_low>0 | d$conf_high<0)
        w <- plotly::add_trace(w,x=d$estimate,y=y,type="scatter",mode="markers",text=.pls_interactive_hover(d,label,lang,digits,decimal_mark=decimal_mark),hoverinfo="text",marker=list(color=ifelse(excludes,orange,blue),symbol=ifelse(excludes,"diamond","circle"),size=9),showlegend=FALSE,inherit=FALSE)
        w <- .pls_interactive_menu(w,c(TRUE,FALSE,FALSE),c(FALSE,TRUE,TRUE),lang)
      }
      w <- plotly::layout(w,title=list(text=e(g$labels$title),y=.98),xaxis=list(title=translate_widget("Estimate","Estimativa"),zeroline=TRUE),yaxis=list(tickmode="array",tickvals=y,ticktext=e(label),autorange="reversed",automargin=TRUE),margin=list(t=105,l=100))
    } else {
      # Preserve facets, support flags and reference lines in the existing static plot.
      # Generic hover information is supplied by Plotly's converter, not an inferential extractor.
      w <- plotly::ggplotly(g,tooltip="all")
    }
  }
  alt <- attr(g,"pls_alt"); note <- g$labels$caption %||% ""
  scope <- translate_widget("Diamonds in the interval view denote marginal intervals excluding zero, not adjusted significance. No p-values are inferred.","Losangos na vista de intervalos indicam intervalos marginais que excluem zero, n\u00e3o signific\u00e2ncia ajustada. Nenhum valor de p \u00e9 inferido.")
  if(toggle) note <- paste(note,scope)
  if(component=="path_diagram") note <- paste(note,translate_widget("Interactive arrows do not encode sign; see coefficients and the static version.","As setas interativas n\u00e3o codificam o sinal; consulte coeficientes e vers\u00e3o est\u00e1tica."))
  w <- plotly::config(w,displaylogo=FALSE,responsive=TRUE,showSendToCloud=FALSE)
  # Plain text alternatives are exposed outside the plot and require no hover interaction.
  w <- htmlwidgets::prependContent(w,htmltools::tags$div(lang=lang,htmltools::tags$p(alt),htmltools::tags$p(note)))
  if(!is.null(file)) {
    tmp <- tempfile(fileext=".html",tmpdir=dirname(file))
    on.exit(unlink(c(tmp,sub("\\.html$","_files",tmp)),recursive=TRUE),add=TRUE)
    htmlwidgets::saveWidget(w,tmp,selfcontained=TRUE,title=g$labels$title)
    if(!file.copy(tmp,file,overwrite=overwrite)) .pls_abort("Could not write HTML file.")
  }
  list(widget=w,static=g,data=d,alt=alt,notes=note,interval_toggle=toggle)
}
