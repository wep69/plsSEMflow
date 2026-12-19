.harmonization_fixture <- function() {
  d <- pls_data("soil_crop")
  m <- pls_model(pls_measurement(
    pls_reflective("X",c("soil_om","soil_cec","soil_whc")),
    pls_reflective("Y",c("leaf_n","leaf_p","leaf_k"))),
    pls_structural(pls_path("X","Y")))
  list(fit=pls_fit(m,d,engine="native"),
       other=pls_fit(m,d[-1L,,drop=FALSE],engine="native"))
}

test_that("legacy output routes reject unrelated bootstrap objects", {
  f <- .harmonization_fixture(); b <- pls_bootstrap(f$fit,R=25,seed=12)
  expect_error(pls_table(f$other,boot=b),"provenance")
  expect_error(pls_report(f$other,file=tempfile(),boot=b),"provenance")
  expect_error(pls_table(f$fit,boot="invalid"),"provenance")
  expect_true(all(pls_table(f$fit,boot=b)$R_boot==25L))
  f$fit$bootstrap <- b
  expect_false("conf_low" %in% names(pls_table(f$fit,boot=FALSE)))
  expect_true("conf_low" %in% names(pls_table(f$fit,boot=NULL)))
})

test_that("legacy path caption reflects actual bootstrap confidence level", {
  skip_if_not_installed("ggplot2")
  f <- .harmonization_fixture(); b <- pls_bootstrap(f$fit,R=25,seed=12,level=.90)
  expect_error(pls_plot(f$other,boot=b),"provenance")
  g <- pls_plot(f$fit,type="paths",boot=b,level=.95)
  expect_match(g$labels$caption,"90%",fixed=TRUE)
})

test_that("interactive hover decimal override is display only", {
  skip_if_not_installed("htmltools")
  d <- data.frame(estimate=.25,conf_low=.10,conf_high=.40)
  before <- serialize(d,NULL)
  txt <- plsSEMflow:::.pls_interactive_hover(d,"X",lang="en",digits=2L,decimal_mark=",")
  expect_match(txt,"0,25",fixed=TRUE)
  expect_match(txt,"0,10",fixed=TRUE)
  expect_identical(serialize(d,NULL),before)
})

test_that("presentation decimal override preserves numeric estimates", {
  skip_if_not_installed("ggplot2")
  f <- .harmonization_fixture()$fit
  a <- pls_present_model(f,lang="en",decimal_mark=",")
  z <- pls_present_model(f,lang="en",decimal_mark=".")
  expect_equal(a$layout$paths$estimate,z$layout$paths$estimate)
  expect_match(a$layout$paths$label[1],",",fixed=TRUE)
  expect_match(z$layout$paths$label[1],".",fixed=TRUE)
  expect_error(pls_present_model(f,decimal_mark=";"),"decimal_mark")
})
