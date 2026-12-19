.influence_model <- function() {
  pls_model(pls_measurement(pls_composite("X", "x", mode="A"),
                            pls_composite("Y", "y", mode="A")),
            pls_structural(pls_path("X", "Y")))
}
test_that("case deletion matches independently calculated correlations", {
  d <- data.frame(x=1:12, y=c(1,3,2,5,4,7,6,9,8,11,10,15))
  f <- pls_fit(.influence_model(),d,engine="native")
  z <- pls_jackknife(f,parameters="path")
  expected <- vapply(seq_len(nrow(d)),function(i) cor(d$x[-i],d$y[-i]),numeric(1))
  expect_equal(z$changes$omitted_estimate,expected,tolerance=1e-7)
  expect_equal(z$changes$full_estimate,rep(cor(d$x,d$y),12),tolerance=1e-7)
  expect_equal(z$summary$max_abs_change,max(abs(expected-cor(d$x,d$y))),tolerance=1e-7)
  expect_true(all(z$units$success))
  expect_equal(z$units$original_rows_removed[[1]],1L)
})
test_that("cluster deletion retains original row provenance and whole clusters", {
  d <- data.frame(x=1:13,y=c(1,3,2,5,4,7,6,9,8,11,10,15,14),g=rep(letters[1:10],length.out=13))
  d$y[2] <- NA_real_
  f <- suppressWarnings(pls_fit(.influence_model(),d,engine="native"))
  z <- pls_jackknife(f,"cluster","g",parameters="path")
  expect_equal(z$settings$n_rows,12)
  expect_equal(z$settings$n_units,10)
  expect_equal(z$units$original_rows_removed[[1]],c(1L,11L))
  expect_false(2L %in% unlist(z$units$original_rows_removed))
  expect_equal(sum(z$units$n_removed),12)
  expected <- vapply(z$units$unit_label,function(g) {
    keep <- !is.na(d$y) & d$g != g; cor(d$x[keep],d$y[keep])
  },numeric(1),USE.NAMES=FALSE)
  expect_equal(z$changes$omitted_estimate,expected,tolerance=1e-7)
})
test_that("failed deletions are recorded and not silently removed", {
  d <- data.frame(x=c(1,1,1,1,2,3),y=c(1,2,3,4,5,6),g=rep(letters[1:3],each=2))
  f <- pls_fit(.influence_model(),d,engine="native")
  z <- suppressWarnings(pls_jackknife(f,"cluster","g",parameters="path"))
  expect_false(z$units$success[3])
  expect_true(nzchar(z$units$error[3]))
  expect_true(is.na(z$changes$omitted_estimate[3]))
  expect_equal(z$summary$units_attempted,3)
  expect_equal(z$summary$units_valid,2)
})
test_that("invalid deletion settings are refused", {
  d <- data.frame(x=1:12,y=(1:12)^2,g=rep(1:2,each=6),missing=NA_character_)
  f <- pls_fit(.influence_model(),d,engine="native")
  expect_error(pls_jackknife(f,"cluster","g"),"three")
  expect_error(pls_jackknife(f,"cluster","missing"),"nonmissing")
  expect_error(pls_jackknife(f,"cluster",d$g),"column")
  expect_error(pls_jackknife(f,parameters="r2"),"families")
  expect_error(pls_jackknife(f,sign_tol=-1),"sign_tol")
  f$native$converged <- FALSE
  expect_error(pls_jackknife(f),"converged")
})
