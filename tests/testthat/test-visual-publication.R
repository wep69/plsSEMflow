# Opt-in until the maintainer has rendered and approved baselines locally.
.visual_publication_fixture <- function() {
  set.seed(109)
  x <- rnorm(80); y <- -.55*x+rnorm(80,sd=.6)
  d <- data.frame(a=x+rnorm(80,sd=.2),b=x+rnorm(80,sd=.2),
                  c=y+rnorm(80,sd=.2),e=y+rnorm(80,sd=.2))
  m <- pls_model(pls_measurement(pls_reflective("Soil_fertility",c("a","b")),
                    pls_reflective("Crop_response",c("c","e"))),
                 pls_structural(pls_path("Soil_fertility","Crop_response")))
  pls_fit(m,d,engine="native")
}
.visual_publication_guard <- function() {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  skip_if(Sys.getenv("PLSSEMFLOW_VISUAL")!="true","Set PLSSEMFLOW_VISUAL=true after reviewing local setup.")
}
test_that("publication diagram visual baseline", {
  .visual_publication_guard()
  vdiffr::expect_doppelganger("path-diagram-monochrome",pls_path_diagram(.visual_publication_fixture(),palette="mono"))
})
test_that("publication forest visual baseline", {
  .visual_publication_guard()
  vdiffr::expect_doppelganger("forest-effects-accessible",pls_publication_plot(.visual_publication_fixture(),"effects"))
})
test_that("publication heatmap visual baseline", {
  .visual_publication_guard()
  vdiffr::expect_doppelganger("cross-loadings-accessible",pls_publication_plot(.visual_publication_fixture(),"cross_loadings"))
})
