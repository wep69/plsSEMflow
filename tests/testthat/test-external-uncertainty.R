.uncertainty_fixture <- function() {
  set.seed(719)
  d <- data.frame(id=rep(seq_len(40),each=2), x=rnorm(80))
  d$y <- .5*d$x+rep(rnorm(40),each=2)+rnorm(80)
  d$group <- ifelse(d$id<=20,"A","B")
  m <- pls_model(pls_measurement(pls_composite("X","x",mode="A"),
                                 pls_composite("Y","y",mode="A")),
                 pls_structural(pls_path("X","Y")))
  list(d=d,m=m,f=pls_fit(m,d[d$id<=20,],engine="native"))
}

test_that("external metrics are computed on the fixed training scale", {
  a <- .uncertainty_fixture(); state <- .Random.seed
  z <- pls_test_uncertainty(a$f,a$d[a$d$id>20,],TRUE,"id",R=39,seed=71)
  expect_identical(.Random.seed,state)
  o <- z$observations; e <- o$observed-o$predicted; b <- o$observed-o$baseline
  expect_equal(z$table$estimate,c(sqrt(mean(e^2)),mean(abs(e)),1-sum(e^2)/sum(b^2),mean(e^2-b^2)))
  expect_equal(z$settings$n_units,20L)
  expect_equal(z$table$conf_low,as.numeric(apply(z$draws,2,quantile,.025)))
})

test_that("external-test safeguards refuse leakage and invalid data", {
  a <- .uncertainty_fixture(); t <- a$d[a$d$id>20,]
  expect_error(pls_test_uncertainty(a$f,t,R=29),"confirmation")
  expect_error(pls_test_uncertainty(a$f,a$d,TRUE,"id",R=29),"overlap")
  t$x[1] <- NA_real_
  expect_error(pls_test_uncertainty(a$f,t,TRUE,"id",R=29),"finite numeric")
})

test_that("unit resampling preserves paired metrics and validity guards", {
  a <- .uncertainty_fixture(); t <- a$d[a$d$id>20,]
  z <- pls_test_uncertainty(a$f,t,TRUE,"id",R=9,seed=71)
  expect_true(all(is.na(z$table$conf_low)))
  expect_equal(z$table$n_valid,rep(9L,4))
  expect_equal(z$draws,pls_test_uncertainty(a$f,t,TRUE,"id",R=9,seed=71)$draws)
})

test_that("multigroup draws are contrasted with shared orientation", {
  a <- .uncertainty_fixture(); state <- .Random.seed
  z <- pls_mga_uncertainty(a$m,a$d,"group","id",R=39,seed=71)
  expect_identical(.Random.seed,state)
  p <- z$fits[[1]]$native$paths; key <- paste0("path::",p$from," -> ",p$to)
  sign <- z$settings$orientation[p$from]*z$settings$orientation[p$to]
  expect_equal(z$draws, z$bootstraps[[1]]$draws[,key,drop=FALSE]-sweep(z$bootstraps[[2]]$draws[,key,drop=FALSE],2,unname(sign),"*"))
  expect_equal(z$comparison$difference,z$comparison$estimate1-z$comparison$estimate2)
  expect_false("p_two_sided" %in% names(z$comparison))
})

test_that("multigroup rejects shared experimental units", {
  a <- .uncertainty_fixture(); a$d$group[1] <- "B"
  expect_error(pls_mga_uncertainty(a$m,a$d,"group","id",R=29),"crosses groups")
})
