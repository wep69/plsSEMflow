.safety_measurement <- function() pls_measurement(
  pls_reflective("X", c("x1", "x2")),
  pls_reflective("Y", c("y1", "y2")),
  pls_reflective("Z", c("z1", "z2")))

test_that("invalid construct names and indicators are rejected", {
  build <- function(cst) pls_model(pls_measurement(cst), pls_structural())
  expect_error(build(pls_reflective(NA_character_, "x1")), "one non-empty name")
  expect_error(build(pls_reflective("X", character())), "non-empty and unique")
  expect_error(build(pls_reflective("X", c("x1", "x1"))), "non-empty and unique")
  expect_error(build(pls_reflective("X", "X")), "distinct")
})

test_that("all relation types are checked and cycles rejected", {
  mm <- .safety_measurement()
  build <- function(...) pls_model(mm, pls_structural(...))
  expect_error(build(pls_path("X", "X")), "Self paths")
  expect_error(build(pls_moderation("X", "MISSING", "Y")), "Unknown constructs")
  expect_error(build(pls_quadratic("MISSING", "Y")), "Unknown constructs")
  expect_error(build(pls_path("X", "Y"), pls_path("Y", "X")), "Cyclic")
  expect_error(build(pls_moderation("X", "Z", "Y"), pls_path("Y", "Z")), "Cyclic")
  expect_error(pls_nonlinear("X", "Y", degree=2.5), "integer")
  expect_error(pls_nonlinear("X", "Y", degree=1), "integer")
})

test_that("higher order dimensions are validated", {
  build <- function(...) pls_model(pls_measurement(...), pls_structural())
  x <- pls_reflective("X", "x1")
  expect_error(build(x, pls_higher_order("H", c("X", "MISSING"))), "known dimensions")
  expect_error(build(x, pls_higher_order("H", c("X", "H"))), "Cyclic")
})

test_that("overlapping mediation and direct declarations do not duplicate edges", {
  m <- pls_model(.safety_measurement(), pls_structural(pls_path("X", "Y"), pls_mediation("X", "Y", "Z")))
  p <- plsSEMflow:::.pls_paths_df(m)
  expect_equal(nrow(p), 3L)
  expect_false(anyDuplicated(p[c("from", "to")]) > 0L)
  expect_equal(plsSEMflow:::.pls_topological(c("Z", "Y", "X"), p$from, p$to), c("X", "Y", "Z"))
})

test_that("unsupported data and routing fail before fitting", {
  m <- pls_model(.safety_measurement(), pls_structural(pls_path("X", "Y")))
  d <- data.frame(x1=1:10,x2=2:11,y1=3:12,y2=4:13,z1=5:14,z2=6:15)
  expect_error(pls_fit(m, as.matrix(d)), "data frame")
  expect_error(pls_fit(m, d, ordered="missing"), "manifest indicators")
  expect_error(pls_fit(m, d, engine="cSEM", multilevel=TRUE), "explicit level")
  expect_error(pls_fit(m, d, engine="cSEM", ordered="x1"), "ordered indicators")
  d$x1 <- ordered(d$x1)
  expect_error(pls_fit(m, d, engine="native"), "ordered")
})

test_that("native Mode B rejects collinearity rather than returning arbitrary weights", {
  m <- pls_model(pls_measurement(pls_composite("X", c("x1","x2")), pls_reflective("Y", c("y1","y2"))), pls_structural(pls_path("X","Y")))
  d <- data.frame(x1=1:20,x2=2*(1:20),y1=sin(1:20),y2=cos(1:20))
  expect_error(pls_fit(m,d,engine="native"), "Rank-deficient Mode B")
})
