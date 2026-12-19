.publication_fixture <- function() {
  set.seed(410)
  x <- rnorm(90); y <- .5*x+rnorm(90)
  d <- data.frame(a=x+rnorm(90,sd=.3),b=x+rnorm(90,sd=.3),
    c=y+rnorm(90,sd=.3),e=y+rnorm(90,sd=.3),g=rep(1:30,each=3))
  m <- pls_model(pls_measurement(pls_reflective("X",c("a","b")),
    pls_reflective("Y",c("c","e"))),pls_structural(pls_path("X","Y")))
  pls_fit(m,d,engine="native")
}

test_that("publication tables retain numeric precision and optional interpretation", {
  f <- .publication_fixture()
  a <- pls_publication_table(f,"paths",lang="pt")
  b <- pls_publication_table(f,"paths",lang="en",interpretation=FALSE)
  expect_identical(a$estimate,pls_table(f,"paths")$estimate)
  expect_identical(a$estimate,b$estimate)
  expect_false("interpretation" %in% names(b))
  expect_true(all(is.na(a$conf_low)))
  expect_equal(attr(a,"publication_settings")$R,0L)
  expect_true(length(attr(a,"publication_notes"))>0)
})

test_that("path uncertainty is linked to the fit and records actual resampling settings", {
  f <- .publication_fixture()
  b <- pls_bootstrap(f,R=30,seed=102,unit="cluster",cluster="g",interval="basic")
  t <- pls_publication_table(f,"paths",boot=b)
  expect_equal(t$n_valid,unname(colSums(is.finite(b$draws[,"path::X -> Y",drop=FALSE]))))
  expect_equal(t$CI_method,"basic")
  expect_equal(attr(t,"publication_settings")$n_units,30L)
  expect_equal(attr(t,"publication_settings")$seed,102)
  expect_equal(attr(pls_publication_table(f,"total",boot=b),"publication_settings")$interval,"percentile")
  b$reference <- NULL
  expect_error(pls_publication_table(f,"paths",boot=b),"provenance")
})

test_that("measurement pairs are not duplicated and bootstrap metadata are explicit", {
  f <- .publication_fixture()
  t <- pls_publication_table(f,"htmt2",R=29,seed=44,cluster="g")
  expect_equal(nrow(t),1L)
  expect_equal(t$metric,"HTMT2")
  expect_true("boot_se" %in% names(t))
  expect_equal(attr(t,"publication_settings")$n_units,30L)
  expect_error(pls_publication_table(f,"r2",R=30),"only for HTMT")
})

test_that("prediction and conditional tables are extracted from separate result objects", {
  f <- .publication_fixture()
  p <- pls_predict(f,folds=3,repeats=1,seed=3,cluster="g")
  t <- pls_publication_table(p,"prediction")
  expect_identical(t$Q2_score,p$summary$Q2_score)
  z <- pls_conditional_interpret(f,"X","Y",R=29,seed=1,cluster="g")
  c <- pls_publication_table(z,"conditional_slopes")
  expect_identical(c$estimate,z$slopes$estimate)
  expect_true("boot_se" %in% names(c))
  expect_equal(attr(c,"publication_settings")$unit,"cluster")
  expect_error(pls_publication_table(f,"prediction"),"separate result")
})
