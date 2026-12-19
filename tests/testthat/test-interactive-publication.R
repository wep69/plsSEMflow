.interactive_fixture <- function() {
  set.seed(912)
  a <- rnorm(72); b <- .6*a+rnorm(72,sd=.7)
  d <- data.frame(a1=a+rnorm(72,sd=.2),a2=a+rnorm(72,sd=.2),b1=b+rnorm(72,sd=.2),b2=b+rnorm(72,sd=.2))
  m <- pls_model(pls_measurement(pls_reflective("X",c("a1","a2")),pls_reflective("Y",c("b1","b2"))),pls_structural(pls_path("X","Y")))
  pls_fit(m,d,engine="native")
}
.interactive_skip <- function() {
  for(p in c("plotly","ggplot2","htmlwidgets","htmltools")) skip_if_not_installed(p)
}

test_that("interactive point view preserves original effects and static alternative", {
  .interactive_skip(); f <- .interactive_fixture()
  w <- pls_interactive_plot(f,"effects",lang="pt")
  expect_s3_class(w$widget,"htmlwidget"); expect_false(w$interval_toggle)
  expect_identical(w$data,attr(w$static,"pls_plot_data"))
  expect_equal(w$data$estimate,pls_publication_table(f,"effects",lang="pt")$estimate)
  expect_true(nzchar(w$alt)); expect_length(plotly::plotly_build(w$widget)$x$data,1)
})

test_that("bootstrap controls preserve paired estimates and hide interval traces", {
  .interactive_skip(); f <- .interactive_fixture(); b <- pls_bootstrap(f,R=49,seed=5)
  w <- pls_interactive_plot(f,"effects",boot=b)
  expect_true(w$interval_toggle)
  a <- plotly::plotly_build(w$widget)$x
  expect_length(a$data,3); expect_false(a$data[[1]]$visible)
  expect_equal(unlist(a$layout$updatemenus[[1]]$buttons[[1]]$args[[2]]),c(TRUE,FALSE,FALSE))
  expect_equal(unlist(a$layout$updatemenus[[1]]$buttons[[2]]$args[[2]]),c(FALSE,TRUE,TRUE))
  expect_equal(w$data$estimate,pls_publication_table(f,"effects",boot=b)$estimate)
})

test_that("diagram controls retain construct nodes and measurement arrows", {
  .interactive_skip(); f <- .interactive_fixture(); b <- pls_bootstrap(f,R=49,seed=8)
  w <- pls_interactive_plot(f,"path_diagram",boot=b)
  expect_true(w$interval_toggle); expect_equal(nrow(w$data$nodes),2); expect_equal(nrow(w$data$indicators),4)
  a <- plotly::plotly_build(w$widget)$x
  expect_length(a$data,4); expect_length(a$layout$annotations,5)
  expect_equal(unlist(a$layout$updatemenus[[1]]$buttons[[1]]$args[[2]]),c(TRUE,TRUE,TRUE,FALSE))
  expect_equal(w$data$paths$estimate,f$native$paths$estimate)
})

test_that("heatmap conversion retains numerical source and no false toggle", {
  .interactive_skip(); f <- .interactive_fixture()
  w <- pls_interactive_plot(f,"htmt")
  expect_s3_class(w$widget,"htmlwidget"); expect_false(w$interval_toggle)
  expect_identical(w$data,attr(w$static,"pls_plot_data"))
})

test_that("HTML export is nonempty and protects existing files", {
  .interactive_skip(); skip_if_not_installed("rmarkdown"); skip_if_not(rmarkdown::pandoc_available())
  f <- .interactive_fixture(); dest <- tempfile(fileext=".html"); on.exit(unlink(dest))
  pls_interactive_plot(f,"path_diagram",file=dest)
  expect_true(file.exists(dest)); expect_gt(file.info(dest)$size,0)
  expect_false(dir.exists(sub("\\.html$","_files",dest)))
  expect_error(pls_interactive_plot(f,file=dest),"already exists")
  expect_error(pls_interactive_plot(f,file=tempfile(fileext=".pdf")),"HTML filename")
})

test_that("conditional and prediction conversions preserve support and held-out data", {
  .interactive_skip(); f <- .interactive_fixture()
  z <- pls_conditional_interpret(f,"X","Y")
  w <- pls_interactive_plot(z,"conditional_curve")
  expect_false(w$interval_toggle); expect_identical(w$data,attr(w$static,"pls_plot_data"))
  expect_true("within_joint_support" %in% names(w$data))
  p <- pls_predict(f,folds=3,repeats=1,seed=4)
  v <- pls_interactive_plot(p,"observed_predicted")
  expect_false(v$interval_toggle); expect_identical(v$data,attr(v$static,"pls_plot_data"))
  expect_true(all(v$data$rep==1L))
})
