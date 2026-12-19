.pls_display_number <- function(x,digits,decimal_mark) {
  if(!length(x)) return(character())
  out <- rep("NA",length(x)); finite <- is.finite(x)
  out[finite] <- formatC(x[finite],format="f",digits=digits,decimal.mark=decimal_mark)
  out[is.infinite(x)] <- as.character(x[is.infinite(x)])
  out
}

.pls_pub_headers <- function(n,lang) {
  pt <- c(from="Origem",to="Destino",construct="Construto",target="Alvo",attribute="Atributo",importance="Import\u00e2ncia",performance="Desempenho",indicator="Indicador",estimate="Estimativa",loading="Carga",weight="Peso",conf_low="IC inferior",conf_high="IC superior",boot_se="EP bootstrap",n_valid="R\u00e9plicas v\u00e1lidas",valid_fraction="Propor\u00e7\u00e3o v\u00e1lida",interpretation="Interpreta\u00e7\u00e3o",effect="Efeito",path="Caminho",metric="M\u00e9trica",classification="Classifica\u00e7\u00e3o",term="Termo",correlation="Correla\u00e7\u00e3o",difference="Diferen\u00e7a",R="R\u00e9plicas",CI_method="M\u00e9todo do IC",own="Indicador pr\u00f3prio")
  en <- c(from="From",to="To",construct="Construct",target="Target",attribute="Attribute",importance="Importance",performance="Performance",indicator="Indicator",estimate="Estimate",loading="Loading",weight="Weight",conf_low="CI lower",conf_high="CI upper",boot_se="Bootstrap SE",n_valid="Valid draws",valid_fraction="Valid fraction",interpretation="Interpretation",effect="Effect",path="Path",metric="Metric",classification="Classification",term="Term",correlation="Correlation",difference="Difference",R="Draws",CI_method="CI method",own="Own indicator")
  m <- if(lang=="pt") pt else en
  z <- unname(m[n]); z[is.na(z)] <- n[is.na(z)]; z
}

#' Format and export publication tables
#'
#' Numeric source values remain unchanged. Word, HTML and LaTeX use a display
#' copy; Excel retains numeric cells and uses the spreadsheet application's locale.
#' Existing interpretation text is not translated or recomputed.
#' @param table Data frame, preferably from pls_publication_table().
#' @param file Optional output file with docx, xlsx, html or tex extension.
#' @param lang Header and missing-value label language.
#' @param digits Decimal places for displayed numeric values.
#' @param decimal_mark Decimal point or comma, default determined by lang.
#' @param notes Include existing methodological notes.
#' @param overwrite Permit replacing an existing output file.
#' @return Invisibly a file path when exporting; otherwise a list with raw data,
#'   display data, notes and settings.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' tab <- pls_table(fit, component = "paths")
#' fmt <- pls_format_table(tab, lang = "pt")
#' fmt$display
#' # LaTeX export (via knitr) and guarded optional backends:
#' if (requireNamespace("knitr", quietly = TRUE)) {
#'   pls_format_table(tab, file = tempfile(fileext = ".tex"), lang = "pt")
#' }
#' if (requireNamespace("openxlsx", quietly = TRUE)) {
#'   pls_format_table(tab, file = tempfile(fileext = ".xlsx"), lang = "pt")
#' }
#' if (requireNamespace("flextable", quietly = TRUE)) {
#'   pls_format_table(tab, file = tempfile(fileext = ".docx"), lang = "pt")
#' }
#' @export
pls_format_table <- function(table,file=NULL,lang=c("en","pt"),digits=3L,
                             decimal_mark=NULL,notes=TRUE,overwrite=FALSE) {
  lang <- match.arg(lang)
  if(!is.data.frame(table) || !ncol(table) || anyDuplicated(names(table))) .pls_abort("table must have unique named columns.")
  if(any(!vapply(table,function(x) is.atomic(x) && is.null(dim(x)),logical(1)))) .pls_abort("Only atomic vector columns are supported.")
  if(!is.numeric(digits)||length(digits)!=1L||!is.finite(digits)||digits<0||digits>12||digits!=floor(digits)) .pls_abort("digits must be an integer from 0 to 12.")
  if(is.null(decimal_mark)) decimal_mark <- if(lang=="pt") "," else "."
  if(length(decimal_mark)!=1L||is.na(decimal_mark)||!decimal_mark %in% c(".",",")) .pls_abort("decimal_mark must be a point or comma.")
  for(v in list(notes,overwrite)) if(!is.logical(v)||length(v)!=1L||is.na(v)) .pls_abort("notes and overwrite must be logical scalars.")
  nt <- if(notes) as.character(attr(table,"publication_notes")) else character()
  headers <- .pls_pub_headers(names(table),lang)
  if(anyDuplicated(headers)) .pls_abort("Translated headers are ambiguous.")
  disp <- as.data.frame(lapply(table,function(x) if(is.numeric(x)) .pls_display_number(x,digits,decimal_mark) else ifelse(is.na(x),"NA",as.character(x))),check.names=FALSE,stringsAsFactors=FALSE)
  names(disp) <- headers
  if(is.null(file)) return(list(raw=table,display=disp,notes=nt,settings=attr(table,"publication_settings")))
  if(!is.character(file)||length(file)!=1L||is.na(file)||!nzchar(file)) .pls_abort("Invalid file.")
  ext <- tolower(tools::file_ext(file)); if(!ext %in% c("docx","xlsx","html","tex")) .pls_abort("Supported extensions: docx, xlsx, html, tex.")
  if(file.exists(file)&&!overwrite) .pls_abort("File exists; set overwrite=TRUE.")
  if(!dir.exists(dirname(file))) .pls_abort("Output directory does not exist.")
  if(ext=="xlsx") {
    .pls_require("openxlsx")
    wb <- openxlsx::createWorkbook(); openxlsx::addWorksheet(wb,"Data")
    raw <- table; names(raw) <- headers
    # Inf has no Excel numeric representation; preserve explicitly as text in a separate sheet.
    nonfinite <- which(vapply(raw,function(x) is.numeric(x)&&any(is.infinite(x)),logical(1)))
    if(length(nonfinite)) {
      inf <- do.call(rbind,lapply(nonfinite,function(j) data.frame(row=which(is.infinite(raw[[j]])),column=names(raw)[j],value=as.character(raw[[j]][is.infinite(raw[[j]])]))))
      openxlsx::addWorksheet(wb,"Infinite_values"); openxlsx::writeData(wb,"Infinite_values",inf)
      for(j in nonfinite) raw[[j]][is.infinite(raw[[j]])] <- NA_real_
    }
    openxlsx::writeData(wb,"Data",raw,keepNA=TRUE,na.string="NA")
    num <- which(vapply(raw,is.numeric,logical(1)))
    if(nrow(raw)&&length(num)) openxlsx::addStyle(wb,"Data",openxlsx::createStyle(numFmt=if(digits==0) "0" else paste0("0.",strrep("0",digits))),rows=seq_len(nrow(raw))+1L,cols=num,gridExpand=TRUE)
    openxlsx::addWorksheet(wb,"Notes"); openxlsx::writeData(wb,"Notes",data.frame(note=c(nt,"Excel displays numeric cells using its application locale. Infinite values, if present, are recorded separately.")))
    openxlsx::saveWorkbook(wb,file,overwrite=overwrite)
  } else if(ext=="docx" || ext=="html") {
    .pls_require("flextable")
    if(!nrow(disp)) .pls_abort("No table rows to render.")
    ft <- flextable::flextable(disp); ft <- flextable::theme_booktabs(ft)
    if(length(nt)) ft <- flextable::add_footer_lines(ft,values=nt)
    ft <- flextable::autofit(ft)
    if(ext=="docx") flextable::save_as_docx(ft,path=file) else flextable::save_as_html(ft,path=file,lang=lang)
  } else {
    .pls_require("knitr")
    # kable escapes text including LaTeX special characters. Notes are a second
    # escaped one-column table, not injected as raw LaTeX commands.
    tex <- as.character(knitr::kable(disp,format="latex",escape=TRUE,row.names=FALSE))
    if(length(nt)) tex <- c(tex,"",as.character(knitr::kable(data.frame(Note=nt),format="latex",escape=TRUE,row.names=FALSE)))
    writeLines(enc2utf8(tex),file,useBytes=TRUE)
  }
  invisible(file)
}
