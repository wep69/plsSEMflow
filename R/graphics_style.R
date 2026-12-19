# Shared publication styling. Internal helpers; no new public dependency.
.pls_graphics_style <- function(palette, base_size, label_width) {
  palette <- match.arg(palette, c("accessible", "mono"))
  if (!is.numeric(base_size) || length(base_size)!=1L || !is.finite(base_size) || base_size<=0)
    .pls_abort("base_size must be a positive finite number.")
  if (!is.numeric(label_width) || length(label_width)!=1L || !is.finite(label_width) || label_width<8 || label_width!=floor(label_width))
    .pls_abort("label_width must be an integer of at least 8.")
  colors <- if (palette=="accessible") c(main="#0072B2", contrast="#D55E00", light="#B7DCEF", low="#F4C6A5", high="#9BCBE7", node="#E5F3FA") else c(main="#222222", contrast="#555555", light="#CCCCCC", low="#EEEEEE", high="#999999", node="#E8E8E8")
  list(colors=colors, base_size=base_size, wrap=function(x) vapply(as.character(x),function(z) paste(strwrap(z,width=label_width),collapse="\n"),character(1),USE.NAMES=FALSE))
}

.pls_graphics_alt <- function(g, alt) {
  # ggplot2 alt labels are useful to HTML tooling; the attribute works across versions.
  if (utils::packageVersion("ggplot2") >= "3.3.6") g <- g+ggplot2::labs(alt=alt)
  attr(g,"pls_alt") <- alt
  g
}
