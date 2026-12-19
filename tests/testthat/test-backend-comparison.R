test_that("loading orientation matches by key and detects ambiguous vectors", {
  a <- data.frame(construct=rep(c("X","Y"),each=2),indicator=c("x1","x2","y1","y2"),loading=c(.8,.6,.7,.7))
  b <- a; b$loading <- c(-.8,-.6,.7,-.7); b <- b[c(4,2,1,3),]
  z <- plsSEMflow:::.pls_loading_orientation(a,b,c("X","Y"))
  expect_equal(z$orientation,c(-1,NA_real_)); expect_equal(z$cosine,c(-1,0))
  expect_error(plsSEMflow:::.pls_loading_orientation(a,b[-1,],c("X","Y")),"keys")
})

test_that("orientation aligns path endpoints without discarding zero paths", {
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),pls_reflective("Y",c("y1","y2")),pls_reflective("Z",c("z1","z2"))),pls_structural(pls_path("X","Y"),pls_path("Y","Z"),pls_path("X","Z")))
  d <- data.frame(x1=1:8,x2=2:9,y1=3:10,y2=4:11,z1=5:12,z2=6:13)
  p <- matrix(0,3,3,dimnames=list(c("X","Y","Z"),c("X","Y","Z")))
  p["Y","X"] <- .5; p["Z","Y"] <- -.4
  load <- data.frame(name=c("x1","x2","y1","y2","z1","z2"),block=rep(c("X","Y","Z"),each=2),loading=rep(.8,6))
  f <- structure(list(model=m,data=d,estimator="PLS",engine="plspm",backend=list(path_coefs=p,outer_model=load),audit=list()),class="plssem_fit")
  g <- f; g$backend$outer_model$loading[1:2] <- -.8; g$backend$path_coefs["Y","X"] <- -.5
  z <- plsSEMflow:::.pls_compare_fit_pair(f,g)$comparison
  expect_equal(z$abs_diff,rep(0,3)); expect_equal(z$raw_abs_diff[z$path=="X -> Y"],1)
  expect_equal(z$aligned_estimate[z$path=="X -> Z"],0)
  g$data$x1[1] <- 0
  expect_error(plsSEMflow:::.pls_compare_fit_pair(f,g),"differ")
})

test_that("comparison controls reject invalid tolerances", {
  expect_error(plsSEMflow:::.pls_check_comparison_controls(0),"min_alignment")
  expect_error(plsSEMflow:::.pls_check_comparison_controls(.8,-1),"tolerance")
})

test_that("IPMA table maps named importance and performance without swapping", {
  a <- matrix(c(0,.4,.2,0),2,dimnames=list(c("Y","X"),c("Y","X")))
  x <- structure(list(Construct=list(Importance=a,Performance=c(X=65,Y=40))),class="cSEMIPMA")
  z <- pls_ipma_table(x,"Y",c("X","Y"))
  expect_equal(z$importance,c(.2,0)); expect_equal(z$performance,c(65,40))
  expect_error(pls_ipma_table(x,"Y","missing"),"schema|missing")
  expect_error(pls_ipma_table(x,"Y",c("X","X")),"unique")
})

test_that("installed cSEM IPMA schema can be extracted from simulated composites", {
  skip_if_not_installed("cSEM")
  set.seed(822); x <- runif(120,20,80); y <- .6*x+runif(120,10,30)
  d <- data.frame(x1=x,x2=x+runif(120,0,5),y1=y,y2=y+runif(120,0,5))
  m <- pls_model(pls_measurement(pls_composite("X",c("x1","x2"),mode="A"),pls_composite("Y",c("y1","y2"),mode="A")),pls_structural(pls_path("X","Y")))
  f <- pls_fit(m,d,engine="cSEM")
  ip <- suppressWarnings(pls_ipma(f)); z <- pls_ipma_table(ip,"Y","X")
  expect_equal(z$importance,unname(ip$Construct$Importance["Y","X"]))
  expect_equal(z$performance,unname(ip$Construct$Performance["X"]))
})

test_that("MICOM rejects a single cSEM fit before permutation", {
  skip_if_not_installed("cSEM")
  f <- structure(list(engine="cSEM",backend=structure(list(),class="cSEMResults_default")),class="plssem_fit")
  expect_error(pls_micom(f,R=9),"at least two")
})
