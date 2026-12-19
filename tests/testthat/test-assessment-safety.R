test_that("reliability degeneracy does not produce NaN or misleading single-indicator values", {
  alpha <- plsSEMflow:::.pls_alpha
  rhoc <- plsSEMflow:::.pls_rhoc
  x <- c(-1, 1, -1, 1)
  expect_equal(alpha(cbind(x, x)), 1)
  expect_true(is.na(alpha(cbind(x, -x))))
  expect_true(is.na(alpha(cbind(x))))
  expect_equal(rhoc(c(.8, .8)), 2.56/3.28)
  expect_true(is.na(rhoc(1)))
  expect_true(is.na(rhoc(c(1, -1))))
})

test_that("HTMT returns NA for a single indicator or zero within-block correlation", {
  htmt <- plsSEMflow:::.pls_htmt
  x <- c(-1,-1,1,1); z <- c(-1,1,-1,1)
  d <- data.frame(x1=x,x2=z,y1=x,y2=x)
  H <- htmt(d,list(X=c("x1","x2"),Y=c("y1","y2")))
  expect_identical(H["X","Y"], NA_real_)
  expect_identical(H["Y","X"], NA_real_)
  H <- htmt(d,list(X="x1",Y=c("y1","y2")))
  expect_identical(H["X","Y"], NA_real_)
  H <- htmt(transform(d,x2=x),list(X=c("x1","x2"),Y=c("y1","y2")))
  expect_equal(H["X","Y"], 1)
})

test_that("VIF distinguishes numerical collinearity from independent predictors", {
  vif <- plsSEMflow:::.pls_diagnostic_vif
  x <- c(-1,-1,1,1); z <- c(-1,1,-1,1)
  expect_equal(vif(cbind(x,z)),c(1,1))
  expect_equal(vif(cbind(x,x,z)),c(Inf,Inf,1))
  expect_true(is.na(vif(matrix(1,4,1))))
  expect_equal(vif(cbind(x)),1)
})

test_that("native diagnostics use fixed scores, preserve row positions and accept non-syntactic names", {
  x <- rep(c(-1,-1,1,1),3); z <- rep(c(-1,1,-1,1),3)
  d <- data.frame(x=x,y=x+z); d$unused <- NA_real_
  m <- pls_model(pls_measurement(pls_reflective("Soil index","x"),pls_reflective("Crop yield","y")),pls_structural(pls_path("Soil index","Crop yield")))
  f <- pls_fit(m,d,engine="native")
  sa <- pls_structural_assess(f); ma <- pls_measurement_assess(f)
  expect_equal(sa$r2$R2[2], .5, tolerance=1e-10)
  expect_equal(sa$r2$R2_adjusted[2], .45, tolerance=1e-10)
  expect_equal(sa$f2$f2,1,tolerance=1e-10)
  expect_true(all(is.na(ma$reliability$AVE)))
  expect_identical(f$native$preprocessing$rows_used,seq_len(nrow(d)))
  d$y[3] <- NA_real_
  expect_warning(f2 <- pls_fit(m,d,engine="native"),"omitted")
  expect_identical(f2$native$preprocessing$rows_omitted,3L)
  expect_identical(f2$native$preprocessing$rows_used,setdiff(seq_len(nrow(d)),3L))
  expect_equal(pls_measurement_assess(f2)$diagnostics$n_used,11L)
})

test_that("perfect structural fit has undefined f2 rather than infinity", {
  d <- data.frame(x=1:10,y=1:10)
  m <- pls_model(pls_measurement(pls_reflective("A","x"),pls_reflective("B","y")),pls_structural(pls_path("A","B")))
  f <- pls_fit(m,d,engine="native")
  expect_equal(pls_structural_assess(f)$r2$R2[2],1)
  expect_identical(pls_structural_assess(f)$f2$f2,NA_real_)
  expect_true(any(grepl("f2 values are undefined",pls_audit(f)$notes)))
})

test_that("audit flags provisional nonconverged results and empty schemas remain typed", {
  d <- data.frame(x=1:10,y=1:10)
  m <- pls_model(pls_measurement(pls_composite("A","x"),pls_composite("B","y")),pls_structural(pls_path("A","B")))
  f <- pls_fit(m,d,engine="native")
  f$native$converged <- FALSE # deliberately constructed audit state
  expect_true(any(grepl("did not converge",pls_audit(f)$issues)))
  expect_named(pls_measurement_assess(f)$reliability,c("construct","alpha","rhoC","AVE"))
  expect_equal(nrow(pls_measurement_assess(f)$reliability),0L)
})
