soil_meas_fase4 <- function() {
  pls_measurement(
    pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index")))
}
soil_fits_fase4 <- function() {
  d <- pls_data("soil_crop"); meas <- soil_meas_fase4()
  mk <- function(rels)
    pls_fit(pls_model(meas, do.call(pls_structural, rels)), d,
            engine = "native")
  list(
    mediation = mk(list(pls_path("SOIL", "NUTR"),
                        pls_path("NUTR", "YIELD"))),
    full = mk(list(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"),
                   pls_path("SOIL", "YIELD"))),
    direct_only = mk(list(pls_path("SOIL", "NUTR"),
                          pls_path("SOIL", "YIELD"))))
}

test_that("BIC/GM/Akaike match manual score-equation formulas", {
  fits <- soil_fits_fase4()
  sel <- pls_model_select(fits, target = "YIELD",
                          criteria = c("bic", "gm", "akaike"))
  expect_s3_class(sel, "plssem_model_select")
  n <- 360
  # Independent manual computation from the native scores.
  manual <- do.call(rbind, lapply(fits, function(f) {
    from <- f$native$paths$from[f$native$paths$to == "YIELD"]
    b <- f$native$paths$estimate[f$native$paths$to == "YIELD"]
    y <- f$native$scores$YIELD
    sse <- sum((y - drop(as.matrix(
      f$native$scores[, from, drop = FALSE]) %*% b))^2)
    k <- length(from) + 1
    c(sse = sse, bic = n * log(sse / n) + k * log(n))
  }))
  expect_equal(sel$table$sse, unname(manual[, "sse"]), tolerance = 1e-10)
  expect_equal(sel$table$bic, unname(manual[, "bic"]), tolerance = 1e-10)
  # Saturated reference is SOIL + NUTR -> YIELD, i.e. the full candidate.
  expect_equal(sel$saturated$predictors, c("SOIL", "NUTR"))
  mse_sat <- 1 - fits$full$native$r2[["YIELD"]]
  expect_equal(sel$saturated$mse, unname(mse_sat), tolerance = 1e-10)
  expect_equal(sel$table$gm,
               sel$table$sse / mse_sat + sel$table$k * log(n),
               tolerance = 1e-10)
  expect_equal(sum(sel$table$akaike_weight), 1, tolerance = 1e-12)
  w <- exp(-0.5 * sel$table$delta_bic)
  expect_equal(sel$table$akaike_weight, w / sum(w), tolerance = 1e-12)
  expect_equal(sel$selected$bic, "full")
  expect_equal(sel$selected$gm, "full")
  expect_equal(sel$table$rank_bic, c(2L, 1L, 3L))
  expect_output(print(sel), "predictive model selection")
  expect_true(any(grepl("not theoretical confirmation", sel$cautions,
                        fixed = TRUE)))
  pt <- pls_model_select(fits, target = "YIELD", criteria = "bic",
                         lang = "pt")
  expect_true(any(grepl("confirma", pt$cautions, fixed = TRUE)))
  # Target resolution through the unique common sink.
  expect_equal(pls_model_select(fits, criteria = "bic")$target, "YIELD")
})

test_that("selection recovers the true model under known truth", {
  set.seed(7); n <- 300
  x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n)
  sim <- data.frame(x1 = x1, x2 = x2, x3 = x3,
                    y = 0.5 * x1 + 0.4 * x2 + rnorm(n, sd = 0.77))
  meas <- pls_measurement(pls_reflective("X1", "x1"),
                          pls_reflective("X2", "x2"),
                          pls_reflective("X3", "x3"),
                          pls_reflective("Y", "y"))
  mk <- function(rels)
    pls_fit(pls_model(meas, do.call(pls_structural, rels)), sim,
            engine = "native")
  fits <- list(
    true = mk(list(pls_path("X1", "Y"), pls_path("X2", "Y"))),
    under = mk(list(pls_path("X1", "Y"))),
    over = mk(list(pls_path("X1", "Y"), pls_path("X2", "Y"),
                   pls_path("X3", "Y"))),
    intercept = mk(list(pls_path("X1", "X2"))))
  sel <- pls_model_select(fits, target = "Y", folds = 5L, repeats = 2L,
                          seed = 1L)
  expect_equal(sel$selected$bic, "true")
  expect_equal(sel$selected$gm, "true")
  expect_gt(sel$table$akaike_weight[sel$table$model == "true"], 0.5)
  expect_equal(sel$table$predictors[sel$table$model == "intercept"],
               "(intercept only)")
  expect_true(any(grepl("intercept-only", sel$cautions, fixed = TRUE)))
  expect_true(any(grepl("not indicator-level CVPAT", sel$cautions,
                        fixed = TRUE)))
  expect_equal(nrow(sel$pairwise), 6L)
  expect_true(all(sel$table$cv_score_rmse > 0))
  # Score loss is reproducible under the same seed and restores the RNG.
  set.seed(99); before <- .Random.seed
  sel_b <- pls_model_select(fits, target = "Y",
                            criteria = "score_loss", folds = 5L,
                            repeats = 2L, seed = 1L)
  expect_identical(.Random.seed, before)
  expect_equal(sel_b$table$cv_score_loss, sel$table$cv_score_loss)
})

test_that("same-data and same-target requirements fail actionably", {
  fits <- soil_fits_fase4()
  d <- pls_data("soil_crop")
  # Different rows: one candidate refit on a subset.
  fits_sub <- fits
  fits_sub$full <- pls_fit(fits$full$model, d[1:300, ], engine = "native")
  expect_error(pls_model_select(fits_sub, target = "YIELD",
                                criteria = "bic"),
               "different rows")
  # Different values in an indicator.
  d2 <- d; d2$leaf_n <- d2$leaf_n + 1
  fits_val <- fits
  fits_val$full <- pls_fit(fits$full$model, d2, engine = "native")
  expect_error(pls_model_select(fits_val, target = "YIELD",
                                criteria = "bic"),
               "different values")
  # Target missing from a candidate / different target block.
  expect_error(pls_model_select(fits, target = "CANOPY",
                                criteria = "bic"),
               "not a construct")
  meas_alt <- pls_measurement(
    pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
    pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
    pls_reflective("YIELD", c("grain_yield", "biomass")))
  fits_blk <- fits
  fits_blk$full <- pls_fit(
    pls_model(meas_alt, pls_structural(pls_path("SOIL", "NUTR"),
                                       pls_path("NUTR", "YIELD"),
                                       pls_path("SOIL", "YIELD"))),
    d, engine = "native")
  expect_error(pls_model_select(fits_blk, target = "YIELD",
                                criteria = "bic"),
               "different measurement blocks")
  # Shape errors.
  expect_error(pls_model_select(fits$full, target = "YIELD"),
               "at least two")
  expect_error(pls_model_select(fits, target = "YIELD",
                                criteria = "cvpat"),
               "criteria must contain")
  expect_error(pls_model_select(fits, target = "YIELD",
                                criteria = "cvpat_csem"),
               "exactly two")
  expect_error(pls_model_select(fits, target = "YIELD",
                                criteria = "bic", .testtype = "onesided"),
               "only passed to cSEM")
  dup <- fits; names(dup) <- c("a", "a", "b")
  expect_error(pls_model_select(dup, target = "YIELD", criteria = "bic"),
               "unique")
})

test_that("CVPAT through cSEM matches the direct adapter call", {
  skip_if_not_installed("cSEM")
  fits <- soil_fits_fase4()
  sel <- pls_model_select(fits[c("mediation", "full")], target = "YIELD",
                          criteria = c("bic", "cvpat_csem"), folds = 5L,
                          seed = 1L)
  expect_equal(nrow(sel$cvpat), 1L)
  expect_true(is.finite(sel$cvpat$statistic))
  expect_true(sel$cvpat$p_value >= 0 && sel$cvpat$p_value <= 1)
  expect_equal(sel$cvpat$seed, 1L)
  expect_true(any(grepl("all endogenous constructs", sel$cautions,
                        fixed = TRUE)))
  # Direct adapter identity with the same seed and folds.
  d <- fits$mediation$native$data_used
  fc1 <- pls_fit(fits$mediation$model, d, engine = "cSEM")
  fc2 <- pls_fit(fits$full$model, d, engine = "cSEM")
  cv <- pls_cvpat(fc1, fc2, .seed = 1L, .cv_folds = 5L)
  expect_equal(sel$cvpat$statistic, cv$test_statistic, tolerance = 1e-10)
  expect_equal(sel$cvpat$p_value, cv$p_value, tolerance = 1e-10)
  # Swapping the candidates flips the statistic sign.
  sel_swap <- pls_model_select(fits[c("full", "mediation")],
                               target = "YIELD", criteria = "cvpat_csem",
                               folds = 5L, seed = 1L)
  expect_equal(sel_swap$cvpat$statistic, -sel$cvpat$statistic,
               tolerance = 1e-10)
})

test_that("BIC/GM cross-check against cSEM assess", {
  skip_if_not_installed("cSEM")
  fits <- soil_fits_fase4()
  sel <- pls_model_select(fits[c("mediation", "full")], target = "YIELD",
                          criteria = c("bic", "gm"))
  d <- pls_data("soil_crop")
  for (i in 1:2) {
    fc <- pls_fit(fits[[i]]$model, d, engine = "cSEM")
    a <- cSEM::assess(fc$backend, .quality_criterion = c("bic", "gm"))
    expect_equal(sel$table$bic[i], unname(a$BIC[["YIELD"]]),
                 tolerance = 1e-6)
    expect_equal(sel$table$gm[i], unname(a$GM[["YIELD"]]),
                 tolerance = 1e-6)
  }
})

canopy_fit_fase4 <- function() {
  d <- pls_data("soil_crop")
  m <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("CANOPY", c("ndvi", "lai", "chlorophyll")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("YIELD", c("grain_yield", "biomass",
                                "harvest_index"))),
    pls_structural(pls_mediation("SOIL", "NUTR", "YIELD"),
                   pls_path("CANOPY", "NUTR"),
                   pls_path("CANOPY", "YIELD")))
  pls_fit(m, d, engine = "native")
}

test_that("conditional mediation matches manual score regressions", {
  fit <- canopy_fit_fase4()
  cm <- pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD", "CANOPY",
                                  moderated = "b", R = 0L)
  expect_s3_class(cm, "plssem_conditional_mediation")
  S <- fit$native$scores
  a <- coef(lm(NUTR ~ SOIL + CANOPY, data = S))
  b <- coef(lm(YIELD ~ NUTR + SOIL + CANOPY + NUTR:CANOPY, data = S))
  vals <- cm$table$moderator_value
  expect_equal(cm$table$indirect,
               unname(a[["SOIL"]] * (b[["NUTR"]] +
                                     b[["NUTR:CANOPY"]] * vals)),
               tolerance = 1e-10)
  expect_equal(cm$index$estimate[1],
               unname(a[["SOIL"]] * b[["NUTR:CANOPY"]]),
               tolerance = 1e-10)
  expect_true(is.na(cm$index$estimate[2]))  # quadratic only for "both"
  expect_true(is.na(cm$paths$estimate[cm$paths$term == "a3"]))
  expect_equal(cm$table$total, cm$table$indirect + cm$table$direct,
               tolerance = 1e-12)
  expect_true(cm$settings$mediation_declared)
  expect_output(print(cm), "conditional mediation")
  expect_true(any(grepl("Two-stage estimand", cm$cautions, fixed = TRUE)))
  expect_true(any(grepl("Bootstrap disabled", cm$cautions, fixed = TRUE)))
  # a-path and both-path variants, declared moderator values.
  cm_a <- pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD",
                                    "CANOPY", moderated = "a",
                                    moderator_values = c(-0.5, 0.5),
                                    R = 0L)
  aa <- coef(lm(NUTR ~ SOIL + CANOPY + SOIL:CANOPY, data = S))
  bb <- coef(lm(YIELD ~ NUTR + SOIL + CANOPY, data = S))
  expect_equal(cm_a$table$indirect,
               unname((aa[["SOIL"]] + aa[["SOIL:CANOPY"]] * c(-0.5, 0.5)) *
                        bb[["NUTR"]]),
               tolerance = 1e-10)
  expect_equal(cm_a$index$estimate[1],
               unname(aa[["SOIL:CANOPY"]] * bb[["NUTR"]]),
               tolerance = 1e-10)
  cm_both <- pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD",
                                       "CANOPY", moderated = "both",
                                       R = 49L, seed = 1L, lang = "pt")
  expect_true(is.finite(cm_both$index$estimate[2]))
  expect_true(all(is.finite(cm_both$table$conf_low)))
  expect_true(any(grepl("two-stage", cm_both$cautions, fixed = TRUE)))
  expect_true(any(grepl("quadr", cm_both$cautions, fixed = TRUE)))
})

test_that("conditional mediation recovers known-truth index and effects", {
  set.seed(11); n <- 300
  x <- rnorm(n); w <- rnorm(n)
  med <- 0.5 * x + 0.2 * w + rnorm(n, sd = 0.8)
  sim <- data.frame(x = x, w = w, med = med,
                    y = 0.2 * x + 0.3 * med + 0.25 * med * w + 0.1 * w +
                      rnorm(n, sd = 0.8))
  ms <- pls_model(
    pls_measurement(pls_reflective("X", "x"), pls_reflective("W", "w"),
                    pls_reflective("MED", "med"),
                    pls_reflective("Y", "y")),
    pls_structural(pls_mediation("X", "MED", "Y"),
                   pls_path("W", "MED"), pls_path("W", "Y")))
  cm <- pls_conditional_mediation(pls_fit(ms, sim, engine = "native"),
                                  "X", "MED", "Y", "W",
                                  moderator_values = c(-1, 0, 1),
                                  R = 99L, seed = 1L)
  # Truth on the standardized-score estimand: sd(Y) = sqrt(0.906325).
  sd_y <- sqrt(0.906325)
  truth_indirect <- 0.5 * (0.3 + 0.25 * c(-1, 0, 1)) / sd_y
  expect_true(all(abs(cm$table$indirect - truth_indirect) < 0.08))
  expect_true(cm$table$indirect[3] > cm$table$indirect[1])
  expect_lt(abs(cm$index$estimate[1] - 0.125 / sd_y), 0.06)
  expect_true(cm$index$conf_low[1] < 0.125 / sd_y &&
              cm$index$conf_high[1] > 0.125 / sd_y)
  expect_equal(cm$settings$n_valid, 99L)
  # Seed reproducibility and RNG restoration.
  set.seed(5); before <- .Random.seed
  cm_b <- pls_conditional_mediation(pls_fit(ms, sim, engine = "native"),
                                    "X", "MED", "Y", "W",
                                    moderator_values = c(-1, 0, 1),
                                    R = 99L, seed = 1L)
  expect_identical(.Random.seed, before)
  expect_equal(cm_b$table$conf_low, cm$table$conf_low)
})

test_that("binary moderator, cluster bootstrap, and guards", {
  set.seed(3); n <- 240
  irr <- rbinom(n, 1, 0.5); x <- rnorm(n)
  med <- 0.5 * x + 0.3 * irr + rnorm(n, sd = 0.8)
  sim <- data.frame(x = x, irr = irr, med = med,
                    y = 0.2 * x + (0.3 + 0.4 * irr) * med +
                      rnorm(n, sd = 0.8),
                    farm = rep(1:40, each = 6))
  ms <- pls_model(
    pls_measurement(pls_reflective("X", "x"), pls_reflective("IRR", "irr"),
                    pls_reflective("MED", "med"),
                    pls_reflective("Y", "y")),
    pls_structural(pls_mediation("X", "MED", "Y"),
                   pls_path("IRR", "MED"), pls_path("IRR", "Y")))
  fit <- pls_fit(ms, sim, engine = "native")
  cm <- pls_conditional_mediation(fit, "X", "MED", "Y", "IRR",
                                  R = 49L, seed = 1L, cluster = "farm")
  expect_true(cm$settings$binary_moderator)
  expect_equal(cm$table$value_label, c("low (observed)", "high (observed)"))
  expect_true(cm$table$indirect[2] > cm$table$indirect[1])
  expect_true(any(grepl("binary moderator", cm$cautions, fixed = TRUE)))
  expect_error(pls_conditional_mediation(fit, "X", "MED", "Y", "IRR",
                                         cluster = "nope"),
               "cluster must name")
  # Extrapolation caution, not an error.
  cm_ex <- pls_conditional_mediation(fit, "X", "MED", "Y", "IRR",
                                     moderator_values = 5, R = 0L)
  expect_true(any(grepl("extrapolation", cm_ex$cautions, fixed = TRUE)))
})

test_that("conditional mediation input errors are actionable", {
  fit <- canopy_fit_fase4()
  expect_error(pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD",
                                         "NOPE"),
               "Available:")
  expect_error(pls_conditional_mediation(fit, "SOIL", "SOIL", "YIELD",
                                         "CANOPY"),
               "distinct")
  # Missing b path: CANOPY -> NUTR exists, NUTR -> CANOPY does not.
  expect_error(pls_conditional_mediation(fit, "SOIL", "YIELD", "CANOPY",
                                         "NUTR"),
               "needs structural paths")
  expect_error(pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD",
                                         "CANOPY",
                                         moderator_values = c(1, 1)),
               "distinct finite")
  expect_error(pls_conditional_mediation(fit, "SOIL", "NUTR", "YIELD",
                                         "CANOPY", R = -1),
               "R must be")
})
