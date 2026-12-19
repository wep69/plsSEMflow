test_that("HTMT2 recovers congeneric correlation in an orthogonal fixture", {
  H <- matrix(1,1,1)
  for(i in 1:3) H <- rbind(cbind(H,H),cbind(H,-H))
  F <- H[,2]; G <- .5*F+sqrt(.75)*H[,3]
  d <- data.frame(a=.8*F+.6*H[,4], b=.6*F+.8*H[,5],
                  c=.9*G+sqrt(.19)*H[,6], e=.7*G+sqrt(.51)*H[,7])
  blocks <- list(X=c("a","b"),Y=c("c","e"))
  expect_equal(plsSEMflow:::.pls_htmt2(d,blocks)["X","Y"],.5,tolerance=1e-12)
  expect_equal(plsSEMflow:::.pls_htmt(d,blocks)["X","Y"],.5*.7*.8/sqrt(.48*.63),tolerance=1e-12)
  d$a <- -d$a
  expect_true(is.na(plsSEMflow:::.pls_htmt2(d,blocks)["X","Y"]))
  expect_true(is.na(plsSEMflow:::.pls_htmt2(d,list(X="a",Y=c("c","e")))["X","Y"]))
})

test_that("score Fornell-Larcker retains undefined diagonal and absolute correlations", {
  scores <- data.frame(A=1:10,B=10:1)
  rel <- data.frame(construct=c("A","B"),AVE=c(.64,NA_real_))
  F <- plsSEMflow:::.pls_fornell_score(scores,rel)
  expect_equal(F["A","A"],.8)
  expect_true(is.na(F["B","B"]))
  expect_equal(F["A","B"],1)
})

.measurement_fixture <- function() {
  set.seed(2301)
  x <- rnorm(120); y <- .65*x+rnorm(120,sd=.65)
  d <- data.frame(a=x+rnorm(120,sd=.25),b=x+rnorm(120,sd=.25),
                  c=y+rnorm(120,sd=.25),e=y+rnorm(120,sd=.25),g=rep(1:30,each=4))
  m <- pls_model(pls_measurement(pls_reflective("X",c("a","b")),pls_reflective("Y",c("c","e"))),
                 pls_structural(pls_path("X","Y")))
  pls_fit(m,d,engine="native")
}

test_that("measurement interpretations preserve estimates across languages and expose cross-loadings", {
  f <- .measurement_fixture()
  en <- pls_measurement_interpret(f); pt <- pls_measurement_interpret(f,lang="pt")
  expect_identical(en$table$estimate,pt$table$estimate)
  expect_false(identical(en$table$interpretation,pt$table$interpretation))
  expect_equal(nrow(en$cross_loadings),8L)
  expect_equal(sum(en$cross_loadings$own),4L)
  expect_equal(nrow(en$htmt_intervals),2L)
  expect_true(all(is.na(en$htmt_intervals$conf_low)))
  expect_true(all(c("HTMT2","Fornell-Larcker","cross_loading") %in% en$table$metric))
  expect_error(pls_measurement_interpret(f,R=-1),"nonnegative")
  expect_error(pls_measurement_interpret(f,unit="cluster",cluster="bad"),"column")
})

test_that("cluster bootstrap is reproducible and interval guards count all draws", {
  f <- .measurement_fixture()
  old <- .Random.seed
  a <- pls_measurement_interpret(f,R=99,seed=234,unit="cluster",cluster="g")
  expect_identical(.Random.seed,old)
  b <- pls_measurement_interpret(f,R=99,seed=234,unit="cluster",cluster="g")
  expect_identical(a$htmt_intervals,b$htmt_intervals)
  expect_equal(a$settings$n_units,30L)
  expect_equal(a$htmt_intervals$valid_fraction,a$htmt_intervals$n_valid/99)
  expect_true(all(is.finite(a$htmt_intervals$conf_high)))
  z <- pls_measurement_interpret(f,R=5,seed=234)
  expect_true(all(is.na(z$htmt_intervals$conf_high)))
})

test_that("nonpositive HTMT2 is not silently replaced by absolute correlations", {
  f <- .measurement_fixture()
  d <- f$native$data_used; d$a <- -d$a
  f <- pls_fit(f$model,d,engine="native")
  z <- pls_measurement_interpret(f,R=30,seed=432)
  i <- z$htmt_intervals$metric=="HTMT2"
  expect_true(is.na(z$htmt_intervals$estimate[i]))
  expect_true(is.na(z$htmt_intervals$conf_high[i]))
  expect_equal(z$htmt_intervals$n_valid[i],0)
})
