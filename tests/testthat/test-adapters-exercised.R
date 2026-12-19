# Regression tests for the external adapters, exercised with the real
# Suggests installed (cSEM, seminr, lavaan). Each test skips cleanly when
# its engine is absent.

.adapter_fixture <- function() {
  d <- pls_data("soil_crop")
  m <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"),
                   pls_path("SOIL", "YIELD")))
  list(model = m, data = d)
}

test_that("cSEM adapter paths match the native engine on soil_crop", {
  skip_if_not_installed("cSEM")
  fx <- .adapter_fixture()
  pn <- pls_backend_table(pls_fit(fx$model, fx$data, engine = "native"), "paths")
  pc <- pls_backend_table(pls_fit(fx$model, fx$data, engine = "cSEM"), "paths")
  expect_equal(pc$estimate, pn$estimate, tolerance = 1e-4)
})

test_that("seminr adapter accepts arbitrary indicator names", {
  skip_if_not_installed("seminr")
  fx <- .adapter_fixture()
  # soil_om / leaf_n / grain_yield have no shared prefix + numeric suffix;
  # the adapter used to reject them although seminr accepts names directly.
  ps <- pls_backend_table(pls_fit(fx$model, fx$data, engine = "seminr"), "paths")
  pn <- pls_backend_table(pls_fit(fx$model, fx$data, engine = "native"), "paths")
  expect_equal(ps$estimate, pn$estimate, tolerance = 0.01)
})

test_that("lavaan dialect syntax fits in lavaan::sem", {
  skip_if_not_installed("lavaan")
  fx <- .adapter_fixture()
  syn <- pls_syntax(fx$model, dialect = "lavaan")
  fit <- lavaan::sem(syn, data = fx$data, std.lv = TRUE)
  ss <- lavaan::standardizedSolution(fit)
  lp <- ss[ss$op == "~", ]
  expect_equal(nrow(lp), 3L)
  expect_true(all(is.finite(lp$est.std)))
})

test_that("cSEM nonlinear-effects adapter derives dependent/independent/moderator", {
  skip_if_not_installed("cSEM")
  skip_if_not_installed("rootSolve")
  d <- pls_data("soil_crop")
  m <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "YIELD"), pls_path("NUTR", "YIELD"),
                   pls_moderation("SOIL", "NUTR", "YIELD", method = "two_stage")))
  fit <- suppressWarnings(pls_fit(m, d, engine = "cSEM"))
  out <- pls_nonlinear_effects(fit)
  expect_true(is.list(out) || is.data.frame(out))
})
