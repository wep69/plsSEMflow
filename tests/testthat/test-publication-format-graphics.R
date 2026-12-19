.graphics_fixture <- function() {
  set.seed(521)
  a <- rnorm(72); b <- .5*a+rnorm(72)
  d <- data.frame(a1=a+rnorm(72,sd=.2),a2=a+rnorm(72,sd=.2),b1=b+rnorm(72,sd=.2),b2=b+rnorm(72,sd=.2),g=rep(1:24,each=3))
  m <- pls_model(pls_measurement(pls_reflective("X",c("a1","a2")),pls_reflective("Y",c("b1","b2"))),pls_structural(pls_path("X","Y")))
  pls_fit(m,d,engine="native")
}

test_that("formatting preserves source values and notes", {
  d <- data.frame(estimate=c(.123456,NA,Inf),construct=c("X","Y","Z")); attr(d,"publication_notes") <- "method"
  z <- pls_format_table(d,lang="pt",digits=2)
  expect_identical(z$raw,d); expect_equal(z$display[[1]],c("0,12","NA","Inf")); expect_equal(z$notes,"method")
  expect_equal(pls_format_table(d,lang="en",digits=3)$display[[1]][1],"0.123")
  expect_error(pls_format_table(d,digits=1.5),"digits")
})

test_that("Excel export preserves finite numeric values", {
  skip_if_not_installed("openxlsx")
  d <- data.frame(estimate=c(.123456,.987654)); f <- tempfile(fileext=".xlsx"); on.exit(unlink(f))
  pls_format_table(d,f,lang="pt",digits=2)
  expect_equal(openxlsx::read.xlsx(f,sheet="Data")[[1]],d$estimate)
  expect_error(pls_format_table(d,f),"exists")
})

test_that("LaTeX export escapes text and notes", {
  skip_if_not_installed("knitr")
  d <- data.frame(construct="N_P",estimate=.5); attr(d,"publication_notes") <- "5%"
  f <- tempfile(fileext=".tex"); on.exit(unlink(f)); pls_format_table(d,f)
  s <- paste(readLines(f),collapse="\n"); expect_true(grepl("N\\_P",s,fixed=TRUE)); expect_true(grepl("5\\%",s,fixed=TRUE))
})

test_that("Word and HTML export create nonempty files", {
  skip_if_not_installed("flextable")
  d <- data.frame(estimate=.5); attr(d,"publication_notes") <- "Method"
  for(ext in c("docx","html")) {
    f <- tempfile(fileext=paste0(".",ext)); pls_format_table(d,f)
    expect_true(file.exists(f)); expect_gt(file.info(f)$size,0); unlink(f)
  }
})

test_that("path diagram includes R2 and measurement layout", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture(); g <- pls_path_diagram(f,lang="pt")
  l <- attr(g,"pls_layout"); expect_equal(nrow(l$nodes),2); expect_equal(nrow(l$indicators),4)
  expect_equal(l$paths$estimate,f$native$paths$estimate); expect_true(grepl("R²",l$nodes$label[2],fixed=TRUE))
  expect_true(inherits(ggplot2::ggplot_build(g),"ggplot_built"))
  expect_equal(nrow(attr(pls_path_diagram(f,indicators=FALSE),"pls_layout")$indicators),0)
})

test_that("publication plot builds effects and measurement diagnostics", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture()
  for(k in c("effects","direct","total","loadings","weights","htmt","htmt2","cross_loadings")) {
    g <- pls_publication_plot(f,k); expect_true(inherits(ggplot2::ggplot_build(g),"ggplot_built")); expect_true(nzchar(attr(g,"pls_alt")))
  }
  b <- pls_bootstrap(f,R=30,seed=99); g <- pls_publication_plot(f,"effects",boot=b)
  expect_equal(attr(g,"pls_plot_data")$estimate,pls_publication_table(f,"effects",boot=b)$estimate)
})

test_that("held-out prediction retains row-level values and fold provenance", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture(); p <- pls_predict(f,folds=3,repeats=2,cluster="g",seed=4)
  d <- p$observations; expect_equal(nrow(d),144)
  for(i in seq_len(nrow(p$folds))) {
    a <- p$folds[i,]; z <- d[d$rep==a$rep&d$fold==a$fold&d$construct==a$construct,]
    expect_equal(sum((z$observed-z$predicted)^2),a$SSE)
  }
  g <- pls_publication_plot(p,"observed_predicted",repeat_id=2)
  expect_true(all(attr(g,"pls_plot_data")$rep==2)); expect_true(inherits(ggplot2::ggplot_build(g),"ggplot_built"))
})

test_that("conditional plots retain support flags and do not manufacture intervals", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture(); z <- pls_conditional_interpret(f,"X","Y")
  g <- pls_publication_plot(z,"conditional_curve")
  expect_true(all(is.na(attr(g,"pls_plot_data")$conf_low)))
  expect_true(inherits(ggplot2::ggplot_build(g),"ggplot_built"))
})

test_that("publication style changes do not change numeric plot data", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture()
  a <- pls_publication_plot(f,"cross_loadings",lang="pt")
  b <- pls_publication_plot(f,"cross_loadings",lang="pt",palette="mono",base_size=14,label_width=12)
  expect_identical(attr(a,"pls_plot_data"),attr(b,"pls_plot_data"))
  expect_true(nzchar(attr(b,"pls_alt")))
  expect_silent(ggplot2::ggplot_build(b))
  expect_error(pls_publication_plot(f,"effects",base_size=0),"base_size")
  expect_error(pls_publication_plot(f,"effects",label_width=2),"label_width")
})

test_that("diagram spacing and sign encodings preserve path estimates", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture()
  a <- attr(pls_path_diagram(f),"pls_layout")
  b <- attr(pls_path_diagram(f,palette="mono",layer_gap=7),"pls_layout")
  expect_identical(a$paths$estimate,b$paths$estimate)
  expect_equal(b$nodes$x,c(0,7))
  expect_identical(b$paths$path_sign,ifelse(b$paths$estimate<0,"negative","nonnegative"))
  expect_error(pls_path_diagram(f,layer_gap=0),"layer_gap")
})

test_that("export writes readable alt text without changing the plot", {
  skip_if_not_installed("ggplot2")
  f <- .graphics_fixture(); g <- pls_publication_plot(f,"effects",lang="pt")
  out <- tempfile(fileext=".pdf"); on.exit(unlink(c(out,paste0(out,".alt.txt"))))
  expect_error(pls_save_plot(g,out,dpi=0),"positive")
  expect_error(pls_save_plot(g,out,alt_text=""),"alt_text")
  expect_false(file.exists(out))
  pls_save_plot(g,out,width=5,height=4,alt_text=TRUE)
  expect_gt(file.info(out)$size,0)
  expect_equal(readLines(paste0(out,".alt.txt"),encoding="UTF-8"),enc2utf8(attr(g,"pls_alt")))
})

test_that("export creates valid raster and SVG file signatures where supported", {
  skip_if_not_installed("ggplot2")
  skip_if_not(capabilities("cairo"))
  g <- ggplot2::ggplot(data.frame(x=1:3,y=1:3),ggplot2::aes(x,y))+ggplot2::geom_point()
  png <- tempfile(fileext=".png"); tif <- tempfile(fileext=".tiff"); svg <- tempfile(fileext=".svg")
  on.exit(unlink(c(png,tif,svg)))
  pls_save_plot(g,png,width=2,height=2,dpi=300)
  expect_identical(readBin(png,"raw",8),as.raw(c(137,80,78,71,13,10,26,10)))
  if(capabilities("tiff")) {
    pls_save_plot(g,tif,width=2,height=2,dpi=300)
    sig <- readBin(tif,"raw",4)
    expect_true(identical(sig,as.raw(c(73,73,42,0)))||identical(sig,as.raw(c(77,77,0,42))))
  }
  pls_save_plot(g,svg,width=2,height=2)
  expect_true(any(grepl("<svg",readLines(svg,warn=FALSE),fixed=TRUE)))
})
