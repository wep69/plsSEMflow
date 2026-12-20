.fase5_fixture <- function() {
  d <- pls_data("soil_crop")
  m <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "VIGOR"),
                   pls_path("VIGOR", "YIELD"), pls_path("SOIL", "YIELD"),
                   pls_path("NUTR", "YIELD")))
  list(d = d, m = m, fit = pls_fit(m, d, engine = "native"))
}

.fase5_strip <- function(t) {
  t <- as.data.frame(t)
  attr(t, "publication_notes") <- NULL
  attr(t, "publication_settings") <- NULL
  t
}

test_that("audit checklist defaults to not_assessed, never approval", {
  z <- .fase5_fixture()
  aud <- pls_audit(z$fit)
  expect_true(all(c("issues", "warnings", "notes", "model") %in% names(aud)))
  cl <- aud$checklist
  expect_equal(nrow(cl), 15L)
  expect_true(all(cl$status %in%
    c("reported", "attention", "not_assessed", "not_applicable")))
  st <- stats::setNames(cl$status, cl$item)
  expect_equal(st[["construct_representation"]], "not_assessed")
  expect_equal(st[["measurement_mode_cta"]], "not_assessed")
  expect_equal(st[["htmt_bootstrap_ci"]], "not_assessed")
  expect_equal(st[["overall_fit_test"]], "not_assessed")
  expect_equal(st[["predictive_assessment"]], "not_assessed")
  expect_equal(st[["robustness_endogeneity"]], "not_assessed")
  expect_equal(st[["common_method_bias"]], "not_assessed")
  expect_equal(st[["missing_data"]], "reported")  # soil_crop is complete
  expect_equal(st[["necessity_cipma"]], "not_applicable")
  expect_equal(st[["bootstrap_uncertainty"]], "not_assessed")
  expect_equal(st[["method_sensitivity"]], "not_assessed")
  # settings are recorded even when sensitivity was not assessed
  expect_equal(aud$settings$engine, "native")
  expect_equal(aud$settings$weighting_scheme, "path")
  expect_true(nzchar(aud$settings$software$plsSEMflow))
  # legacy audit table shape is preserved
  tab <- pls_table(z$fit, component = "audit")
  expect_true(all(c("level", "message") %in% names(tab)))
})

test_that("checklist is fed by phase 1-4 objects and declarations", {
  z <- .fase5_fixture(); fit <- z$fit
  boot <- pls_bootstrap(fit, R = 49L, seed = 1L)
  cta <- pls_cta(fit, R = 99L, seed = 1L)
  ft <- pls_fit_test(fit, R = 29L, seed = 1L)
  cmb <- pls_cmb(fit, R = 49L, seed = 1L)
  cip <- pls_cipma(fit, "YIELD", scale_min = 0, scale_max = 100,
                   R = 49L, seed = 1L)
  d2 <- z$d; set.seed(2); d2$soil_om[sample(nrow(d2), 30)] <- NA
  mis <- pls_missing(z$m, d2, method = "em_weight", R = 29L, seed = 1L)
  pred <- pls_predict(fit, folds = 5L, repeats = 2L, seed = 1L)
  mi <- pls_measurement_interpret(fit, R = 49L, seed = 1L)
  aud <- pls_audit(fit, representation = "composite", cta = cta,
                   fit_test = ft, cmb = cmb, missing = mis,
                   prediction = pred, cipma = cip, ipma_reported = TRUE,
                   boot = boot, htmt = mi,
                   robustness = list(nonnormality = "checked",
                                     endogeneity = "argued",
                                     heterogeneity = "checked",
                                     nonlinearity = "checked",
                                     heteroskedasticity = "checked"),
                   method_sensitivity = "scheme and seed checked")
  st <- stats::setNames(aud$checklist$status, aud$checklist$item)
  expect_equal(st[["construct_representation"]], "reported")
  expect_equal(st[["measurement_mode_cta"]], "reported")
  expect_equal(st[["htmt_bootstrap_ci"]], "reported")
  expect_true(st[["overall_fit_test"]] %in% c("reported", "attention"))
  # prediction without CVPAT is attention, and labelled as score-level
  expect_equal(st[["predictive_assessment"]], "attention")
  ev <- aud$checklist$evidence[aud$checklist$item == "predictive_assessment"]
  expect_true(grepl("not indicator-level PLSpredict", ev, fixed = TRUE))
  expect_true(grepl("score loss is not CVPAT", ev, fixed = TRUE))
  expect_equal(st[["common_method_bias"]], "reported")
  expect_equal(st[["missing_data"]], "reported")
  expect_equal(st[["necessity_cipma"]], "reported")
  expect_equal(st[["bootstrap_uncertainty"]], "reported")
  expect_equal(st[["method_sensitivity"]], "reported")
  expect_true(all(st[grepl("^robustness_", names(st))] == "reported"))
  # evidence numbers are copied from the objects
  ev_cmb <- aud$checklist$evidence[aud$checklist$item == "common_method_bias"]
  expect_true(grepl(sprintf("%.2f", max(cmb$table$vif)), ev_cmb, fixed = TRUE))
})

test_that("checklist flags partial and mismatched evidence", {
  z <- .fase5_fixture(); fit <- z$fit
  # common-factor declaration on a native composite fit
  aud <- pls_audit(fit, representation = c(SOIL = "common_factor"))
  st <- stats::setNames(aud$checklist$status, aud$checklist$item)
  expect_equal(st[["construct_representation"]], "attention")
  # justifications count as reported evidence
  aud2 <- pls_audit(fit, mode_justification = "indicators form the index",
                    fit_rationale = "exploratory composite model")
  st2 <- stats::setNames(aud2$checklist$status, aud2$checklist$item)
  expect_equal(st2[["measurement_mode_cta"]], "reported")
  expect_equal(st2[["overall_fit_test"]], "reported")
  # IPMA reported without necessity evidence
  aud3 <- pls_audit(fit, ipma_reported = TRUE)
  st3 <- stats::setNames(aud3$checklist$status, aud3$checklist$item)
  expect_equal(st3[["necessity_cipma"]], "not_assessed")
  # missing values without a pls_missing() result
  d2 <- z$d; d2$soil_om[1:10] <- NA
  aud4 <- pls_audit(z$m, data = d2)
  st4 <- stats::setNames(aud4$checklist$status, aud4$checklist$item)
  expect_equal(st4[["missing_data"]], "not_assessed")
  # audit-only missing result still needs a treatment decision
  mis <- pls_missing(z$m, d2, method = "audit", seed = 1L)
  aud5 <- pls_audit(fit, missing = mis)
  st5 <- stats::setNames(aud5$checklist$status, aud5$checklist$item)
  expect_equal(st5[["missing_data"]], "attention")
  # pt labels
  aud_pt <- pls_audit(fit, lang = "pt")
  expect_true(any(grepl("Representa", aud_pt$checklist$label)))
  expect_equal(aud_pt$checklist$status, pls_audit(fit)$checklist$status)
  # actionable errors
  expect_error(pls_audit(fit, representation = "factor"), "common_factor")
  expect_error(pls_audit(fit, robustness = list(foo = "x")), "robustness")
  expect_error(pls_audit(fit, cta = fit), "pls_cta")
  expect_error(pls_audit(fit, ipma_reported = NA), "ipma_reported")
})

test_that("diagnostic publication tables copy object tables unchanged", {
  z <- .fase5_fixture(); fit <- z$fit
  nca <- pls_nca(fit, "YIELD", R = 49L, seed = 1L)
  cip <- pls_cipma(fit, "YIELD", scale_min = 0, scale_max = 100,
                   R = 49L, seed = 1L)
  cta <- pls_cta(fit, R = 99L, seed = 1L)
  ft <- pls_fit_test(fit, R = 29L, seed = 1L)
  d <- z$d; set.seed(1)
  d$marker1 <- rnorm(nrow(d)); d$marker2 <- 0.8 * d$marker1 + rnorm(nrow(d), sd = .6)
  fit_mk <- pls_fit(z$m, d, engine = "native")
  cmb <- pls_cmb(fit_mk, marker = c("marker1", "marker2"), R = 49L, seed = 1L)
  d2 <- z$d; set.seed(2); d2$soil_om[sample(nrow(d2), 30)] <- NA
  mis <- pls_missing(z$m, d2, method = "em_weight", R = 29L, seed = 1L)
  m2 <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "VIGOR"),
                   pls_path("VIGOR", "YIELD")))
  fit2 <- pls_fit(m2, z$d, engine = "native")
  sel <- pls_model_select(list(full = fit, reduced = fit2), target = "YIELD",
                          folds = 5L, repeats = 2L, seed = 1L)
  cm <- pls_conditional_mediation(fit, from = "SOIL", via = "NUTR",
                                  to = "YIELD", moderator = "VIGOR",
                                  moderated = "b", R = 49L, seed = 1L)
  aud <- pls_audit(fit, representation = "composite", cta = cta)
  cases <- list(
    list(nca, "nca", "table"), list(nca, "nca_bottleneck", "bottleneck"),
    list(cip, "cipma", "table"), list(cip, "cipma_bottleneck", "bottleneck"),
    list(cta, "cta", "table"), list(ft, "fit_test", "table"),
    list(cmb, "cmb", "table"), list(cmb, "cmb_marker", "marker_table"),
    list(mis, "missing", "table"), list(mis, "missing_patterns", "patterns"),
    list(sel, "model_select", "table"),
    list(sel, "model_select_pairwise", "pairwise"),
    list(cm, "conditional_mediation", "table"),
    list(cm, "conditional_mediation_index", "index"),
    list(aud, "audit_checklist", "checklist"))
  for (cs in cases) {
    t <- pls_publication_table(cs[[1]], component = cs[[2]])
    expect_identical(.fase5_strip(t), as.data.frame(cs[[1]][[cs[[3]]]]),
                     info = cs[[2]])
    expect_true(length(attr(t, "publication_notes")) > 0, info = cs[[2]])
    expect_equal(attr(t, "publication_settings")$component, cs[[2]])
  }
  # fit route to the checklist uses default evidence
  t_fit <- pls_publication_table(fit, component = "audit_checklist")
  expect_identical(.fase5_strip(t_fit), pls_audit(fit)$checklist)
  # fit_test table carries HI95/HI99 and decisions
  t_ft <- pls_publication_table(ft, component = "fit_test")
  expect_true(all(c("hi95", "hi99", "decision_95", "decision_99") %in% names(t_ft)))
  # model selection table carries BIC/Akaike/score loss, labelled not CVPAT
  t_sel <- pls_publication_table(sel, component = "model_select")
  expect_true(all(c("bic", "akaike_weight", "cv_score_loss") %in% names(t_sel)))
  expect_true(any(grepl("not CVPAT", attr(t_sel, "publication_notes"))))
})

test_that("diagnostic publication tables refuse wrong or empty objects", {
  z <- .fase5_fixture(); fit <- z$fit
  expect_error(pls_publication_table(fit, component = "cta"),
               "separate result object")
  cmb <- pls_cmb(fit, R = 29L, seed = 1L)
  expect_error(pls_publication_table(cmb, component = "cmb_marker"), "marker=")
  m2 <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("VIGOR", c("ndvi", "lai", "chlorophyll")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "VIGOR"),
                   pls_path("VIGOR", "YIELD")))
  fit2 <- pls_fit(m2, z$d, engine = "native")
  sel <- pls_model_select(list(full = fit, reduced = fit2), target = "YIELD",
                          folds = 5L, repeats = 1L, seed = 1L)
  expect_error(pls_publication_table(sel, component = "model_select_cvpat"),
               "cvpat_csem")
  expect_error(pls_audit(fit, cvpat = sel), "cvpat_csem")
  # no bootstrap is manufactured for diagnostic tables
  cta <- pls_cta(fit, R = 49L, seed = 1L)
  boot <- pls_bootstrap(fit, R = 29L, seed = 1L)
  expect_error(pls_publication_table(cta, component = "cta", boot = boot),
               "Bootstrap is not supported")
})
