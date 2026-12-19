.prep_fixture <- function() {
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),pls_reflective("Y",c("y1","y2"))),pls_structural(pls_path("X","Y")))
  d <- data.frame(x1=c(1,2,3,4,100,101),x2=c(2,4,6,8,200,202),y1=c(1,4,2,5,8,9),y2=c(2,5,1,6,9,10),plot=rep(1:3,each=2))
  list(m=m,d=d)
}
test_that("audit retains original rows and distinguishes missing and infinite", {
  z <- .prep_fixture(); d <- z$d; d$x1[2] <- NA; d$x2[2] <- Inf; d$y1[3] <- NA
  a <- pls_preprocess_audit(z$m,d,cluster="plot",lang="pt")
  expect_equal(a$counts$n_complete,4)
  expect_equal(a$counts$n_units_retained,3)
  expect_equal(a$counts$n_units_fully_retained,1)
  expect_equal(a$row_map$n_infinite[2],1)
  expect_equal(a$row_map$n_missing[2],1)
  expect_equal(sum(a$patterns$n),6)
  expect_error(pls_fit(z$m,d,engine="native"),"Infinite")
})
test_that("ordinal frequencies retain empty levels and numeric declarations", {
  z <- .prep_fixture(); d <- z$d
  d$x1 <- ordered(c("low","low","high","low","high",NA),levels=c("low","medium","high"))
  a <- pls_preprocess_audit(z$m,d,ordered="y1")
  expect_equal(a$indicators$type[c(1,3)],c("ordinal","ordinal"))
  expect_equal(a$categories$x1$n,c(3L,0L,2L))
  expect_error(pls_preprocess_split(z$m,d,1:4,5:6),"numeric")
})
test_that("split scaling uses only training values and preserves raw values", {
  z <- .prep_fixture(); d <- z$d
  a <- pls_preprocess_split(z$m,d,1:4,5:6,cluster="plot")
  expect_equal(unname(a$center["x1"]),2.5)
  expect_equal(unname(a$scale["x1"]),sqrt(5/3))
  expect_equal(unname(a$test_z[,"x1"]),(c(100,101)-2.5)/sqrt(5/3))
  expect_identical(a$test,d[5:6,,drop=FALSE])
  expect_error(pls_preprocess_split(z$m,d,1:4,5:6,ordered="x1"),"ordinal")
  d$x1[5:6] <- c(500,600)
  b <- pls_preprocess_split(z$m,d,1:4,5:6,cluster="plot")
  expect_identical(a$center,b$center)
  expect_identical(a$train_z,b$train_z)
})
test_that("split refuses overlap before deletion and makes omission explicit", {
  z <- .prep_fixture(); d <- z$d; d$x1[5] <- NA
  expect_error(pls_preprocess_split(z$m,d,1:5,6,cluster="plot",na_action="complete"),"overlap")
  expect_error(pls_preprocess_split(z$m,d,1:4,5:6),"Missing")
  expect_warning(a <- pls_preprocess_split(z$m,d,1:4,5:6,cluster="plot",na_action="complete"),"Complete-case")
  expect_equal(a$rows$test_omitted,5L)
  expect_equal(a$rows$test_used,6L)
  expect_error(pls_preprocess_split(z$m,d,1:4,c(4,6)),"disjoint")
})
test_that("constant training columns and invalid test inputs are rejected", {
  z <- .prep_fixture(); d <- z$d; d$x1[1:4] <- 1
  expect_error(pls_preprocess_split(z$m,d,1:4,5:6),"variance")
  d <- z$d; d$x1[6] <- Inf
  expect_error(pls_preprocess_split(z$m,d,1:4,5:6),"Infinite")
  d <- z$d; d$x1 <- matrix(d$x1,ncol=1)
  expect_error(pls_preprocess_split(z$m,d,1:4,5:6),"numeric")
})
