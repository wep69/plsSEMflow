.stability_fixture <- function() {
  d <- cbind("path::X -> Y"=seq_len(100)/100,
             "loading::X =~ x"=c(rep(NA_real_,25),seq_len(75)/100))
  structure(list(engine="native",draws=d,R=100L,level=.80,unit="case",n_units=30L,
    seed=1L,min_valid=20L,min_valid_fraction=.90,
    table=data.frame(parameter=colnames(d),component=c("path","loading"),estimate=c(.55,.7))),
    class="plssem_bootstrap")
}

test_that("prefix intervals agree with quantiles and basic reflection", {
  b <- .stability_fixture(); orig <- b
  s <- pls_boot_stability(b,checkpoints=c(100,40,40),tolerance=.02)
  expect_identical(b,orig)
  p <- subset(s$table,component=="path" & method=="percentile" & R==100)
  z <- subset(s$table,component=="path" & method=="basic" & R==100)
  expect_equal(c(p$conf_low,p$conf_high),c(.109,.901),tolerance=1e-12)
  expect_equal(c(z$conf_low,z$conf_high),c(.199,.991),tolerance=1e-12)
  expect_equal(z$mc_low_lower,1.1-p$mc_high_upper)
  expect_equal(z$mc_high_upper,1.1-p$mc_low_lower)
  expect_equal(p$mc_tail_probability_se,.03,tolerance=1e-12)
  expect_true(is.na(p$within_tolerance))
  expect_false(subset(s$table,component=="path" & method=="percentile" & R==40)$within_tolerance)
  expect_true(all(is.na(subset(s$table,component=="loading")$conf_low)))
  expect_true(all(subset(s$table,component=="loading")$CI_status=="insufficient_draws"))
  expect_equal(nrow(s$comparison),2L)
})

test_that("rank uncertainty uses binomial ranks with explicit unavailable boundaries", {
  expect_equal(plsSEMflow:::.pls_mc_rank_band(1:100,.1,.95),c(5,17))
  expect_equal(plsSEMflow:::.pls_mc_rank_band(1:100,.9,.95),c(84,96))
  expect_true(is.na(plsSEMflow:::.pls_mc_rank_band(1:20,.025,.95)[1]))
  expect_equal(plsSEMflow:::.pls_mc_rank_band(rep(7,100),.5,.95),c(7,7))
})

test_that("BCa comparison requires matching stored jackknife and omits rank bands", {
  b <- .stability_fixture()
  expect_error(pls_boot_stability(b,methods="bca"),"jackknife")
  b$jackknife_draws <- cbind("path::X -> Y"=c(.45,.50,.53,.61,.67),"loading::X =~ x"=rep(.7,5))
  s <- pls_boot_stability(b,methods=c("bca","percentile"),component="path")
  a <- subset(s$table,method=="bca")
  ref <- plsSEMflow:::.pls_bca_limits(.55,b$draws[,1],b$jackknife_draws[,1],.8)
  expect_equal(c(a$conf_low,a$conf_high),ref)
  expect_true(all(is.na(a[,c("mc_low_lower","mc_low_upper","mc_high_lower","mc_high_upper","mc_tail_probability_se")])))
  expect_equal(nrow(s$comparison),1L)
})

test_that("stability validates controls and preserves RNG and language invariance", {
  b <- .stability_fixture(); b$n_units <- 8L; b$unit <- "cluster"
  set.seed(9); before <- .Random.seed
  a <- pls_boot_stability(b,lang="pt"); z <- pls_boot_stability(b,lang="en")
  expect_identical(.Random.seed,before)
  expect_identical(a$table,z$table)
  expect_true(any(grepl("Poucas unidades",a$cautions)))
  expect_error(pls_boot_stability(b,checkpoints=c(10,101)),"checkpoints")
  expect_error(pls_boot_stability(b,tolerance=0),"tolerance")
  expect_error(pls_boot_stability(b,component="absent"),"component")
  b$min_valid <- NULL
  expect_error(pls_boot_stability(b),"metadata")
})

test_that("stored full-run interval is reproduced for an actual native fit", {
  set.seed(701)
  x <- rnorm(60); y <- .6*x+rnorm(60)
  d <- data.frame(x1=x+rnorm(60,sd=.1),x2=x+rnorm(60,sd=.1),
    y1=y+rnorm(60,sd=.1),y2=y+rnorm(60,sd=.1))
  f <- pls_fit(pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
    pls_reflective("Y",c("y1","y2"))),pls_structural(pls_path("X","Y"))),d,engine="native")
  b <- suppressWarnings(pls_bootstrap(f,R=39,seed=3,extended=TRUE,interval="basic"))
  t <- pls_boot_stability(b,methods="basic")$table
  j <- match(b$table$parameter,t$parameter)
  expect_equal(t$conf_low[j],b$table$conf_low)
  expect_equal(t$conf_high[j],b$table$conf_high)
  expect_equal(t$CI_status[j],b$table$CI_status)
})
