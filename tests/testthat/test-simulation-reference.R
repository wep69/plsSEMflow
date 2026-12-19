test_that("generator and standardized latent reference are separated", {
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
    pls_reflective("Y",c("y1","y2"))),pls_structural(pls_path("X","Y")))
  d <- pls_simulate(m,n=40,path_values=c("X -> Y"=.6),seed=12)
  ref <- attr(d,"population_latent_paths")
  expect_equal(ref$generator_coefficient,.6)
  expect_equal(ref$latent_reference,.6/sqrt(1+.6^2))
  expect_equal(unname(attr(d,"population_latent_cor")["X","Y"]),ref$latent_reference)
  v <- pls_validation_case(m,n=80,path_values=c("X -> Y"=.6),R=25,seed=11)
  expect_equal(v$table$truth,ref$latent_reference)
  expect_equal(v$table$generator_coefficient,.6)
  expect_identical(v$table$target,"population_standardized_latent_reference")
})

test_that("correlated parents enter the population latent reference", {
  m <- pls_model(pls_measurement(pls_reflective("Y",c("y1","y2")),
    pls_reflective("M",c("m1","m2")),pls_reflective("X",c("x1","x2"))),
    pls_structural(pls_path("X","M"),pls_path("X","Y"),pls_path("M","Y")))
  d <- pls_simulate(m,n=40,path_values=c("X -> M"=.5,"X -> Y"=.3,"M -> Y"=.4),seed=12)
  r <- attr(d,"population_latent_paths")
  b <- stats::setNames(r$latent_reference,r$path)
  rho <- .5/sqrt(1+.5^2)
  den <- sqrt(1+.3^2+.4^2+2*.3*.4*rho)
  expect_equal(unname(b[c("X -> Y","M -> Y")]),c(.3,.4)/den)
  C <- attr(d,"population_latent_cor")
  expect_equal(C["X","Y"],(.3+.4*rho)/den)
  expect_equal(C["M","Y"],(.4+.3*rho)/den)
  expect_true(min(eigen(C,symmetric=TRUE,only.values=TRUE)$values)>0)
})

test_that("simulation rejects invalid paths and degenerate parameters", {
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
    pls_reflective("Y",c("y1","y2"))),pls_structural(pls_path("X","Y")))
  expect_error(pls_simulate(m,path_values=c("Y -> X"=.3)),"declared paths")
  expect_error(pls_simulate(m,path_values=c("X -> Y"=Inf)),"finite coefficients")
  expect_error(pls_simulate(m,n=20.5),"integer")
  expect_error(pls_simulate(m,indicator_noise=-1),"nonnegative")
  expect_error(pls_simulate(m,path_values=c("X -> Y"=0),structural_noise=0),"Degenerate")
  d <- pls_simulate(m,n=20,seed=22)
  expect_equal(attr(d,"population_latent_paths")$generator_coefficient,.35)
})
