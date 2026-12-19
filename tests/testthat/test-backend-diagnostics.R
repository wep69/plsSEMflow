.backend_fixture_08b <- function() {
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
    pls_reflective("Y",c("y1","y2")),pls_reflective("Z",c("z1","z2"))),
    pls_structural(pls_path("X","Y"),pls_path("Y","Z"),pls_path("X","Z")))
  a <- matrix(0,3,3,dimnames=list(c("X","Y","Z"),c("X","Y","Z")))
  a["Y","X"] <- .5; a["Z","Y"] <- -.4; a["Z","X"] <- .3
  d <- data.frame(x1=1:8,x2=c(1:7,9),y1=c(2:8,10),y2=c(2:8,11),z1=c(1:7,10),z2=c(1:7,11))
  structure(list(engine="plspm",estimator="PLS",model=m,data=d,backend=list(path_coefs=a),audit=list(backend_version="fixture")),class="plssem_fit")
}

test_that("external effects sum signed routes without inventing intervals", {
  f <- .backend_fixture_08b(); e <- pls_backend_table(f,"effects")
  expect_equal(e$estimate[e$from=="X" & e$to=="Z" & e$effect=="total_indirect"],-.2)
  expect_equal(e$estimate[e$from=="X" & e$to=="Z" & e$effect=="total"],.1)
  pub <- pls_publication_table(f,"total")
  expect_true(all(is.na(pub$conf_low)))
  expect_true(all(pub$effect=="total"))
})

test_that("input diagnostics retain sample labels and refuse incomplete data", {
  f <- .backend_fixture_08b(); a <- pls_backend_table(f,"alpha")
  expect_equal(nrow(a),3L); expect_equal(a$n_input,rep(8L,3))
  expect_true(all(grepl("unverified",a$sample_basis)))
  expect_equal(nrow(pls_backend_table(f,"htmt2")),3L)
  expect_equal(nrow(pls_backend_table(f,"formative_vif")),0L)
  f$data$x1[1] <- NA_real_
  expect_error(pls_backend_table(f,"htmt"),"complete finite")
})

test_that("cSEM intervals map named reversed columns and reject ambiguous schemas", {
  p <- data.frame(from=c("X","Y"),to=c("Y","Z"),estimate=c(.5,-.4))
  a <- matrix(c(-.7,-.1,.2,.8),2,dimnames=list(c("95%L","95%U"),c("Z ~ Y","Y ~ X")))
  inf <- list(Path_estimates=list(CI_percentile=a,sd=c("Z ~ Y"=.15,"Y ~ X"=.1)))
  out <- plsSEMflow:::.pls_csem_interval_cells(inf,p,"CI_percentile")
  expect_equal(out$conf_low,c(.2,-.7)); expect_equal(out$conf_high,c(.8,-.1))
  expect_equal(out$boot_se,c(.1,.15))
  rownames(inf$Path_estimates$CI_percentile) <- c("95%U","95%L")
  expect_error(plsSEMflow:::.pls_csem_interval_cells(inf,p,"CI_percentile"),"schema")
})

test_that("external bootstrap refuses missing provenance", {
  f <- .backend_fixture_08b(); f$engine <- "cSEM"
  b <- structure(list(engine="cSEM"),class="plssem_bootstrap")
  expect_error(pls_backend_interval(f,b),"provenance")
})

test_that("installed cSEM path intervals match native backend infer by name", {
  skip_if_not_installed("cSEM")
  set.seed(821); d <- data.frame(x1=rnorm(160)); d$x2 <- d$x1+rnorm(160,sd=.4)
  d$y1 <- .5*d$x1+rnorm(160); d$y2 <- d$y1+rnorm(160,sd=.4)
  d$z1 <- .4*d$y1+rnorm(160); d$z2 <- d$z1+rnorm(160,sd=.4)
  f <- pls_fit(.backend_fixture_08b()$model,d,engine="cSEM")
  b <- pls_bootstrap(f,R=29,seed=821,level=.90)
  expect_warning(a <- pls_backend_interval(f,b),"successful draw counts")
  ref <- cSEM::infer(b$backend,.quantity="CI_percentile",.alpha=.10)$Path_estimates$CI_percentile
  keys <- paste(a$to,"~",a$from)
  expect_equal(a$conf_low,unname(ref[1,keys])); expect_equal(a$conf_high,unname(ref[2,keys]))
  expect_true(all(is.na(a$n_valid)))
  f$data$x1[1] <- f$data$x1[1]+1
  expect_error(pls_backend_interval(f,b),"provenance")
})
