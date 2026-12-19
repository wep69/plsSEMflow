.backend_fixture_08a <- function(engine, backend) {
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
    pls_reflective("Y",c("y1","y2")),pls_reflective("Z",c("z1","z2"))),
    pls_structural(pls_path("X","Y"),pls_path("Y","Z")))
  structure(list(engine=engine,estimator="PLS",model=m,backend=backend,
    audit=list(backend_version="fixture")),class="plssem_fit")
}

test_that("model keys retain zero paths and distinguish backend directions", {
  a <- matrix(0,3,3,dimnames=list(c("Z","X","Y"),c("Y","Z","X")))
  a["Z","Y"] <- -.3
  a["X","Y"] <- 99 # not a declared path in target-by-source orientation
  f <- .backend_fixture_08a("plspm",list(path_coefs=a))
  expect_equal(pls_backend_table(f,"paths")$estimate,c(0,-.3))
  f <- .backend_fixture_08a("seminr",list(path_coef=t(a)))
  expect_equal(pls_backend_table(f,"paths")$estimate,c(0,-.3))
  f <- .backend_fixture_08a("cSEM",list(Estimates=list(Path_estimates=a)))
  expect_equal(pls_backend_table(f,"paths")$estimate,c(0,-.3))
})

test_that("cSEM long tables use response tilde predictor and strict keys", {
  a <- data.frame(Estimate=c(-.3,0),Name=c("Z ~ Y","Y ~ X"))
  f <- .backend_fixture_08a("cSEM",list(Estimates=list(Path_estimates=a)))
  expect_equal(pls_backend_table(f)$estimate,c(0,-.3))
  f$backend$Estimates$Path_estimates <- a[1,,drop=FALSE]
  expect_error(pls_backend_table(f),"missing/duplicate")
  f$backend$Estimates$Path_estimates <- rbind(a,a[1,])
  expect_error(pls_backend_table(f),"missing/duplicate")
})

test_that("measurement and R2 preserve named backend values", {
  a <- data.frame(name=c("z2","x1","y1","z1","x2","y2"),block=c("Z","X","Y","Z","X","Y"),loading=c(.9,.7,.8,.85,.75,.82),weight=rep(.5,6))
  b <- data.frame(R2=c(.49,0,.36),row.names=c("Z","X","Y"))
  f <- .backend_fixture_08a("plspm",list(outer_model=a,inner_summary=b))
  expect_equal(pls_backend_table(f,"loadings")$loading,c(.7,.75,.8,.82,.85,.9))
  expect_equal(pls_backend_table(f,"r2")$R2,c(NA,.36,.49))
  expect_true(all(is.na(pls_backend_table(f,"r2")$R2_adjusted)))
  expect_error(pls_table(f,"loadings",boot=TRUE),"external bootstrap")
  expect_error(pls_table(f,"htmt"),"unavailable")
  f$backend$scores <- matrix(1:9,3,3,dimnames=list(NULL,c("Z","X","Y")))
  expect_identical(names(pls_scores(f)),c("X","Y","Z"))
  pub <- pls_publication_table(f,"loadings",lang="pt")
  expect_true(all(is.na(pub$conf_low)))
  expect_identical(attr(pub,"publication_settings")$engine,"plspm")
})

test_that("malformed matrices and advanced declarations fail closed", {
  f <- .backend_fixture_08a("seminr",list(path_coef=matrix(0,3,3)))
  expect_error(pls_backend_table(f),"matrix schema")
  f$audit$ordered <- "x1"
  expect_error(pls_backend_table(f),"continuous first-order")
  cap <- pls_capabilities()
  expect_true(all(c("version","unified_points","validation") %in% names(cap)))
})

test_that("installed engines return paths with declared keys on simulated data", {
  set.seed(808)
  d <- data.frame(x1=rnorm(120)); d$x2 <- d$x1+rnorm(120,sd=.3)
  d$y1 <- .5*d$x1+rnorm(120); d$y2 <- d$y1+rnorm(120,sd=.3)
  d$z1 <- .4*d$y1+rnorm(120); d$z2 <- d$z1+rnorm(120,sd=.3)
  m <- .backend_fixture_08a("native",NULL)$model
  for(e in c("cSEM","seminr","plssem","plspm")) {
    if(!requireNamespace(e,quietly=TRUE)) next
    f <- pls_fit(m,d,engine=e)
    a <- pls_backend_table(f,"paths")
    expect_identical(a$from,c("X","Y"),info=e)
    expect_identical(a$to,c("Y","Z"),info=e)
    expect_true(all(is.finite(a$estimate)),info=e)
  }
})
