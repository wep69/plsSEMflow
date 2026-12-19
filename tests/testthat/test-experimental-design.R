test_that("compound plot IDs separate repeated labels across blocks", {
  d <- data.frame(block=rep(1:3,each=4),plot=rep(rep(1:2,each=2),3),
                  day=rep(1:2,6),trt=rep(rep(c("A","B"),each=2),3),x=1:12)
  z <- pls_design_audit(d,c("block","plot"),cluster="block",block="block",treatment="trt",occasion="day")
  expect_equal(unlist(z$counts[1,c("n_rows","n_units","n_groups","n_blocks")],use.names=FALSE),c(12,6,3,3))
  expect_equal(z$replication$n_units,c(3,3))
  expect_equal(z$replication$n_groups,c(3,3))
  expect_equal(z$data$x,d$x)
  expect_equal(z$row_map$.pls_unit,rep(1:6,each=2))
  expect_equal(z$unit_sizes$.pls_n_rows,rep(2,6))
  expect_length(z$duplicate_occasion_rows,0)
  expect_error(pls_design_audit(d,"plot",cluster="block"),"one declared")
})

test_that("key coding does not merge separator-like labels or close numeric IDs", {
  d <- data.frame(a=c("a/b","a","a/b","a"), b=c("c","b/c","c","b/c"),t=c(1,1,2,2))
  z <- pls_design_audit(d,c("a","b"),occasion="t")
  expect_equal(z$data$.pls_unit,c(1,2,1,2))
  n <- data.frame(id=c(1,1+1e-14,1))
  expect_equal(pls_design_audit(n,"id")$counts$n_units,2)
  n$id[1] <- NA_real_
  expect_error(pls_design_audit(n,"id"),"complete")
  expect_error(pls_design_audit(transform(d,.pls_unit=1),"a"),"Reserved")
})

test_that("within-unit treatment and duplicate occasions are flagged", {
  d <- data.frame(plot=c(1,1,2,2),day=c(1,1,1,2),trt=c("A","B","A","A"),x=1:4)
  z <- pls_design_audit(d,"plot",occasion="day",treatment="trt")
  expect_equal(z$varying_treatment_units,1L)
  expect_equal(z$duplicate_occasion_rows,c(1,2))
  expect_error(pls_aggregate_units(z,"x",TRUE),"spanning")
  z2 <- pls_design_audit(d,"plot",occasion="day")
  expect_error(pls_aggregate_units(z2,"x",TRUE),"duplicated")
})

test_that("unit means require explicit acknowledgment and preserve group keys", {
  d <- data.frame(block=c(1,1,1,2,2),plot=c(1,1,2,1,1),x=c(1,3,8,10,14),y=c(2,4,9,11,15))
  z <- pls_design_audit(d,c("block","plot"),cluster="block")
  expect_error(pls_aggregate_units(z,"x"),"acknowledge")
  a <- pls_aggregate_units(z,c("x","y"),TRUE)
  expect_equal(a$x,c(2,8,12)); expect_equal(a$y,c(3,9,13))
  expect_equal(a$.pls_n_rows,c(2,1,2)); expect_equal(a$.pls_cluster,c(1,1,2))
  expect_error(pls_aggregate_units(z,"plot",TRUE),"identifiers")
  d$x[1] <- NA_real_
  expect_error(pls_aggregate_units(pls_design_audit(d,c("block","plot")),"x",TRUE),"complete finite")
})

test_that("generated group IDs are accepted by native grouped workflows", {
  set.seed(923)
  d <- data.frame(block=rep(1:6,each=8),plot=rep(rep(1:4,each=2),6),day=rep(1:2,24))
  x <- rnorm(48); y <- .6*x+rnorm(48)
  d$x1 <- x+rnorm(48,sd=.2); d$x2 <- x+rnorm(48,sd=.2)
  d$y1 <- y+rnorm(48,sd=.2); d$y2 <- y+rnorm(48,sd=.2)
  z <- pls_design_audit(d,c("block","plot"),occasion="day")
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),pls_reflective("Y",c("y1","y2"))),pls_structural(pls_path("X","Y")))
  f <- pls_fit(m,z$data,engine="native")
  p <- pls_predict(f,folds=3,repeats=1,cluster=".pls_cluster",seed=923)
  expect_true(all(vapply(split(p$assignments$fold,p$assignments$unit),function(k) length(unique(k))==1L,logical(1))))
  expect_equal(p$settings$n_units,24L)
})
