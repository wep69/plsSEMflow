.audit_fixture <- function() {
  set.seed(804)
  x <- rnorm(96); y <- 0.6*x + rnorm(96)
  d <- data.frame(x1=x+rnorm(96,0,.3), x2=x+rnorm(96,0,.3),
                  y1=y+rnorm(96,0,.3), y2=y+rnorm(96,0,.3),
                  plot_id=rep(11:22, each=8))
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
                                pls_reflective("Y",c("y1","y2"))),
                 pls_structural(pls_path("X","Y")))
  list(m=m,d=d)
}

test_that("training projection reproduces native scores", {
  z <- .audit_fixture(); f <- pls_fit(z$m,z$d,engine="native",scheme="centroid")
  expect_equal(plsSEMflow:::.pls_apply_scores(f,z$d), f$native$scores, tolerance=1e-10)
  p <- pls_predict(f,folds=4,repeats=2,seed=9)
  expect_true(all(is.finite(p$summary$RMSE)))
  expect_identical(p$settings$target,"construct scores")
  expect_error(pls_predict(f,folds=1),"folds")
})

test_that("bootstrap uses the actual complete-case sample and stored settings", {
  z <- .audit_fixture(); z$d$x1[1] <- NA_real_
  f <- suppressWarnings(pls_fit(z$m,z$d,engine="native",scheme="centroid"))
  b <- suppressWarnings(pls_bootstrap(f,R=30,seed=9,unit="cluster",cluster="plot_id"))
  expect_equal(b$cluster, f$native$data_used$plot_id)
  expect_equal(b$n_clusters,12)
  expect_equal(b$table$estimate[b$table$component=="path"],f$native$paths$estimate)
  expect_true(all(b$table$valid_fraction>=0 & b$table$valid_fraction<=1))
  expect_error(pls_bootstrap(f,R=0),"R must")
  expect_error(pls_bootstrap(f,level=1),"level")
})

test_that("missing cluster identifiers fail informatively", {
  z <- .audit_fixture(); z$d$plot_id[1] <- NA_integer_
  f <- pls_fit(z$m,z$d,engine="native")
  expect_error(pls_bootstrap(f,R=30,unit="cluster",cluster="plot_id"),"Missing cluster")
})

test_that("native fit refuses unsupported specifications", {
  z <- .audit_fixture()
  expect_error(pls_fit(z$m,z$d,engine="native",ordered="x1"),"ordered")
  expect_error(pls_fit(z$m,z$d,engine="native",multilevel=TRUE),"multilevel")
  m <- pls_model(z$m$measurement,pls_structural(pls_path("X","Y"),pls_quadratic("X","Y")))
  expect_error(pls_fit(m,z$d,engine="native"),"linear first-order")
  expect_error(pls_fit(z$m,z$d,engine="plspm",estimator="PLSc"),"does not support")
})

test_that("sign alignment transforms paths and both measurement coefficients", {
  z <- .audit_fixture(); f <- pls_fit(z$m,z$d,engine="native")$native
  g <- f
  g$paths$estimate <- -g$paths$estimate
  g$loadings$loading[g$loadings$construct=="X"] <- -g$loadings$loading[g$loadings$construct=="X"]
  g$weights$weight[g$weights$construct=="X"] <- -g$weights$weight[g$weights$construct=="X"]
  expect_equal(plsSEMflow:::.pls_boot_extract(g,f),plsSEMflow:::.pls_boot_extract(f))
})
