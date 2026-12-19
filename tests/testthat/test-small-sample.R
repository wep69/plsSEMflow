test_that("ridge structural sensitivity matches analytical values", {
  C <- matrix(c(1,.5,.4,.5,1,.3,.4,.3,1),3,3,
              dimnames=list(c("X","Z","Y"),c("X","Z","Y")))
  z <- pls_ridge_structural(C,"Y",c("X","Z"),c(0,.5))
  expect_equal(z$estimate,c(1/3,2/15,.225,.125),tolerance=1e-10)
  expect_true(all(z$status == "ok"))
  expect_lt(z$condition_number[3],z$condition_number[1])
})
test_that("singular and indefinite correlations are distinguished", {
  C <- matrix(c(1,1,.4,1,1,.4,.4,.4,1),3,3,
              dimnames=list(c("X","Z","Y"),c("X","Z","Y")))
  expect_warning(z <- pls_ridge_structural(C,"Y",c("X","Z"),c(0,.5)),"undefined")
  expect_true(all(is.na(z$estimate[1:2])))
  expect_equal(z$estimate[3:4],rep(.16,2))
  C[2,3] <- C[3,2] <- -.4
  expect_error(pls_ridge_structural(C,"Y",c("X","Z"),.5),"indefinite")
  expect_error(pls_ridge_structural(C,"Y",c("X","X"),.5),"distinct")
})
test_that("Monte Carlo reports denominators and failure bounds", {
  s <- data.frame(scenario_id="A",truth=.3)
  k <- 0L
  z <- pls_mc_small_sample(s,function(s) {
    k <<- k+1L
    if(k==1L) stop("failed")
    if(k==2L) return(c(estimate=.4,conf_low=NA_real_,conf_high=NA_real_))
    if(k==3L) return(c(estimate=.2,conf_low=-.1,conf_high=.4))
    c(estimate=.5,conf_low=.4,conf_high=.6)
  },M=4)
  a <- z$summary
  expect_equal(a$estimates_valid,3)
  expect_equal(a$intervals_valid,2)
  expect_equal(a$coverage,.5)
  expect_equal(a$coverage_lower_all,.25)
  expect_equal(a$coverage_upper_all,.75)
  expect_equal(a$null_exclusion,.5)
  expect_equal(a$bias,mean(c(.1,-.1,.2)))
  expect_equal(z$draws$error[1],"failed")
})
test_that("Monte Carlo is reproducible and restores RNG state and kind", {
  set.seed(88); before <- .Random.seed; kind <- RNGkind()
  s <- data.frame(scenario_id=c("A","B"),truth=c(0,.3))
  f <- function(s) { x <- stats::rnorm(1); c(estimate=x,conf_low=x-1,conf_high=x+1) }
  a <- pls_mc_small_sample(s,f,M=5,seed=12)
  b <- pls_mc_small_sample(s,f,M=5,seed=12)
  expect_identical(a,b)
  expect_identical(.Random.seed,before)
  expect_identical(RNGkind(),kind)
  expect_equal(length(unique(a$draws$seed)),10)
})
test_that("Monte Carlo retains invalid callbacks and warnings", {
  s <- data.frame(scenario_id="A",truth=0)
  z <- pls_mc_small_sample(s,function(s) {warning("test warning"); 1},M=2)
  expect_equal(z$summary$intervals_valid,0)
  expect_true(is.na(z$summary$coverage))
  expect_equal(z$summary$coverage_lower_all,0)
  expect_equal(z$summary$coverage_upper_all,1)
  expect_true(all(grepl("test warning",z$draws$warning)))
  expect_error(pls_mc_small_sample(s,function(s) 1,M=1),"Invalid M")
})
