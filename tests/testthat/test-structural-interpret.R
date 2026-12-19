.structural_fixture <- function(direct=TRUE) {
  set.seed(303)
  x <- rnorm(120); m <- .5*x+rnorm(120); z <- .4*x+.3*m+rnorm(120)
  y <- .2*x+.6*m-.4*z+rnorm(120)
  d <- data.frame(x=x,m=m,z=z,y=y,g=rep(1:30,each=4))
  mm <- pls_measurement(pls_composite("X","x",mode="A"),pls_composite("M","m",mode="A"),
    pls_composite("Z","z",mode="A"),pls_composite("Y","y",mode="A"))
  pp <- list(pls_path("X","M"),pls_path("X","Z"),pls_path("M","Z"),pls_path("M","Y"),pls_path("Z","Y"))
  if(direct) pp <- c(pp,list(pls_path("X","Y")))
  pls_fit(pls_model(mm,do.call(pls_structural,pp)),d,engine="native")
}

test_that("recursive decomposition includes parallel and serial routes", {
  f <- .structural_fixture(); p <- f$native$paths
  coef <- function(x,y) p$estimate[p$from==x & p$to==y]
  out <- pls_structural_interpret(f); e <- subset(out$effects,from=="X" & to=="Y")
  expected <- coef("X","M")*coef("M","Y")+coef("X","Z")*coef("Z","Y")+coef("X","M")*coef("M","Z")*coef("Z","Y")
  expect_equal(sum(e$effect=="specific_indirect"),3L)
  expect_equal(e$estimate[e$effect=="total_indirect"],expected)
  expect_equal(e$estimate[e$effect=="total"],expected+coef("X","Y"))
  expect_equal(out$mediation$classification[out$mediation$from=="X" & out$mediation$to=="Y"],"undetermined")
  expect_error(pls_structural_interpret(f,max_paths=1),"max_paths")
  expect_identical(out$effects$estimate,pls_structural_interpret(f,lang="pt")$effects$estimate)
})

test_that("classification distinguishes evidence and constraints", {
  classify <- plsSEMflow:::.pls_mediation_class
  expect_equal(classify(c(.1,.3),c(.2,.4)),"complementary")
  expect_equal(classify(c(.1,.3),c(-.4,-.2)),"competitive")
  expect_equal(classify(c(-.1,.1),c(.2,.4)),"indirect_only")
  expect_equal(classify(c(.1,.3),c(-.2,.2)),"direct_only")
  expect_equal(classify(c(-.1,.1),c(0,.2)),"neither_detected")
  expect_equal(classify(c(NA,NA),c(.2,.4)),"undetermined")
  z <- pls_structural_interpret(.structural_fixture(FALSE))
  expect_equal(z$mediation$classification[z$mediation$from=="X" & z$mediation$to=="Y"],"direct_constrained")
})

test_that("paired bootstrap uses within-draw products and rejects mismatches", {
  f <- .structural_fixture(); b <- pls_bootstrap(f,R=99,seed=38,unit="cluster",cluster="g")
  result <- pls_structural_interpret(f,b,level=.90)
  e <- subset(result$effects,from=="X" & to=="Y")
  D <- b$draws; get <- function(a,z) D[,paste0("path::",a," -> ",z)]
  ind <- get("X","M")*get("M","Y")+get("X","Z")*get("Z","Y")+get("X","M")*get("M","Z")*get("Z","Y")
  total <- ind+get("X","Y"); good <- is.finite(total)
  expect_equal(e$n_valid[e$effect=="total"],sum(good))
  expect_equal(unname(c(e$conf_low[e$effect=="total"],e$conf_high[e$effect=="total"])),unname(quantile(total[good],c(.05,.95))))
  expect_equal(result$settings$n_units,30L)
  b$reference <- NULL
  expect_error(pls_structural_interpret(f,b),"provenance")
})

test_that("insufficient joint draws suppress every interval for a pair", {
  f <- .structural_fixture(); b <- pls_bootstrap(f,R=30,seed=32)
  b$draws[1:10,"path::X -> Y"] <- NA_real_
  e <- subset(pls_structural_interpret(f,b)$effects,from=="X" & to=="Y")
  expect_true(all(is.na(e$conf_low)))
  expect_true(all(e$n_valid<=20))
  expect_true(all(e$valid_fraction<=2/3))
})

test_that("frozen path algebra agrees with independent matrix reference", {
  p <- data.frame(from=c("X","X","M","M","Z","X"),to=c("M","Z","Z","Y","Y","Y"),
                  estimate=c(.5,.4,.3,.6,-.4,.2))
  routes <- plsSEMflow:::.pls_effect_routes(p,100L)
  rr <- Filter(function(x) x$from=="X" && x$to=="Y",routes)
  est <- vapply(rr,function(x) prod(p$estimate[x$edges]),numeric(1))
  expect_equal(sort(est),sort(c(.3,-.16,-.06,.2)),tolerance=1e-12)
  expect_equal(sum(est),.28,tolerance=1e-12)
  expect_equal(sum(est[lengths(lapply(rr,function(x)x$edges))>1L]),.08,tolerance=1e-12)
})
