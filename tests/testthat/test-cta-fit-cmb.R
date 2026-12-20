soil_fit_fase2 <- function() {
  d <- pls_data("soil_crop")
  m <- pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
                   pls_path("NUTR", "YIELD")))
  pls_fit(m, d, engine = "native")
}

test_that("CTA borrows indicators deterministically and reports verdicts", {
  fit <- soil_fit_fase2()
  cta <- pls_cta(fit, R = 199L, seed = 1L)
  expect_s3_class(cta, "plssem_cta")
  expect_equal(cta$table$borrowed_from, c("NUTR", "YIELD", "SOIL"))
  expect_equal(cta$table$n_tetrads, c(2L, 2L, 2L))
  expect_true(all(cta$table$verdict %in%
                    c("reflective_consistent", "reflective_rejected")))
  expect_true(all(is.finite(cta$tetrads$p_adj)))
  expect_true(all(cta$tetrads$p_adj >= cta$tetrads$p_value - 1e-12))
  expect_output(print(cta), "confirmatory tetrad")
  # Same seed reproduces; caller RNG is restored.
  set.seed(123); before <- .Random.seed
  cta2 <- pls_cta(fit, R = 199L, seed = 1L)
  expect_identical(.Random.seed, before)
  expect_equal(cta$tetrads$p_value, cta2$tetrads$p_value)
  # No borrowing: 3-indicator constructs are not testable, not dropped.
  nb <- pls_cta(fit, borrow = FALSE, R = 0L)
  expect_true(all(nb$table$verdict == "not_testable"))
  expect_true(all(nb$table$status == "not_testable"))
  expect_equal(nrow(nb$tetrads), 0L)
  # Portuguese cautions carry the theory-first warning.
  pt <- pls_cta(fit, constructs = "SOIL", R = 99L, seed = 1L, lang = "pt")
  expect_true(any(grepl("Teoria primeiro", pt$cautions, fixed = TRUE)))
})

test_that("CTA distinguishes reflective from two-dimensional indicators", {
  set.seed(7); n <- 400
  A <- rnorm(n); F1 <- rnorm(n); F2 <- 0.2 * F1 + rnorm(n, 0, sqrt(1 - 0.04))
  mk <- function(z, l = 0.85) l * z + rnorm(n, 0, sqrt(1 - l^2))
  sim <- data.frame(a1 = mk(A), a2 = mk(A), a3 = mk(A), a4 = mk(A),
                    b1 = mk(F1), b2 = mk(F1), b3 = mk(F2), b4 = mk(F2))
  ms <- pls_model(
    pls_measurement(pls_reflective("A", paste0("a", 1:4)),
                    pls_formative("B", paste0("b", 1:4))),
    pls_structural(pls_path("A", "B")))
  cta <- pls_cta(pls_fit(ms, sim, engine = "native"), R = 499L, seed = 1L)
  expect_equal(cta$table$verdict[cta$table$construct == "A"],
               "reflective_consistent")
  expect_equal(cta$table$verdict[cta$table$construct == "B"],
               "reflective_rejected")
  # Tetrad estimate matches the correlation definition exactly.
  S <- cor(sim[, paste0("a", 1:4)])
  expect_equal(cta$tetrads$estimate[1],
               S[1, 2] * S[3, 4] - S[1, 3] * S[2, 4], tolerance = 1e-12)
})

test_that("CTA 2-indicator borrowing tests only the cross tetrad", {
  set.seed(3); n <- 300
  A <- rnorm(n); B <- 0.5 * A + rnorm(n, 0, sqrt(0.75))
  mk <- function(z) 0.8 * z + rnorm(n, 0, 0.6)
  sim <- data.frame(a1 = mk(A), a2 = mk(A),
                    b1 = mk(B), b2 = mk(B), b3 = mk(B))
  ms <- pls_model(
    pls_measurement(pls_reflective("A", c("a1", "a2")),
                    pls_reflective("B", paste0("b", 1:3))),
    pls_structural(pls_path("A", "B")))
  cta <- pls_cta(pls_fit(ms, sim, engine = "native"), R = 199L, seed = 1L)
  expect_equal(cta$table$n_tetrads[cta$table$construct == "A"], 1L)
  expect_equal(cta$borrowing$pattern[cta$borrowing$construct == "A"], "cross")
  S <- cor(sim)
  expect_equal(cta$tetrads$estimate[cta$tetrads$construct == "A"],
               S["a1", "b1"] * S["a2", "b2"] - S["a1", "b2"] * S["a2", "b1"],
               tolerance = 1e-12)
})

test_that("CTA input errors are actionable", {
  fit <- soil_fit_fase2()
  expect_error(pls_cta(fit, constructs = "NOPE"), "Available:")
  expect_error(pls_cta(fit, R = -1), "non-negative integer")
  expect_error(pls_cta(fit, level = 1.5), "between zero and one")
  expect_error(pls_cta(list()), "plssem_fit")
})

test_that("fit test reports estimated and saturated models explicitly", {
  fit <- soil_fit_fase2()
  ft <- pls_fit_test(fit, R = 49L, seed = 1L)
  expect_s3_class(ft, "plssem_fit_test")
  expect_equal(sort(unique(ft$table$model)), c("estimated", "saturated"))
  expect_equal(sort(unique(ft$table$measure)), c("dg", "duls", "srmr"))
  expect_true(all(is.finite(ft$table$estimate)))
  expect_true(all(ft$table$hi99 >= ft$table$hi95))
  expect_true(all(ft$table$decision_95 %in% c("reject", "do_not_reject")))
  expect_output(print(ft), "overall model fit")
  # Point discrepancies match the composite-implied definition.
  S <- ft$implied$empirical; Sigma <- ft$implied$sigma_estimated
  r <- S - Sigma; p <- nrow(S)
  expect_equal(ft$table$estimate[ft$table$model == "estimated" &
                                   ft$table$measure == "srmr"],
               sqrt(sum(r[lower.tri(r, diag = TRUE)]^2) / (p * (p + 1) / 2)),
               tolerance = 1e-12)
  expect_equal(ft$table$estimate[ft$table$model == "estimated" &
                                   ft$table$measure == "duls"],
               sum(r[lower.tri(r)]^2), tolerance = 1e-12)
  ev <- eigen(solve(S, Sigma), only.values = TRUE)$values
  expect_equal(ft$table$estimate[ft$table$model == "estimated" &
                                   ft$table$measure == "dg"],
               0.5 * sum(log10(ev)^2), tolerance = 1e-10)
  # R = 0: estimates only.
  ft0 <- pls_fit_test(fit, saturated = "estimated", R = 0L)
  expect_true(all(is.na(ft0$table$hi95)))
  expect_true(all(is.na(ft0$table$decision_95)))
  # Alias dl maps to duls; Portuguese caution rejects the isolated cutoff.
  pt <- pls_fit_test(fit, measures = "dl", saturated = "saturated",
                     R = 49L, seed = 1L, lang = "pt")
  expect_equal(unique(pt$table$measure), "duls")
  expect_true(any(grepl("0,08", pt$cautions, fixed = TRUE)))
})

test_that("fit test separates correct from misspecified structural models", {
  set.seed(7); n <- 400
  A <- rnorm(n); B <- 0.5 * A + rnorm(n, 0, sqrt(0.75))
  C <- 0.5 * B + 0.4 * A + rnorm(n, 0, 0.8)
  mk <- function(z) 0.8 * z + rnorm(n, 0, 0.6)
  sim <- data.frame(a1 = mk(A), a2 = mk(A), a3 = mk(A),
                    b1 = mk(B), b2 = mk(B), b3 = mk(B),
                    c1 = mk(C), c2 = mk(C), c3 = mk(C))
  meas <- pls_measurement(pls_reflective("A", paste0("a", 1:3)),
                          pls_reflective("B", paste0("b", 1:3)),
                          pls_reflective("C", paste0("c", 1:3)))
  m_ok <- pls_model(meas, pls_structural(pls_path("A", "B"),
                                         pls_path("A", "C"), pls_path("B", "C")))
  m_bad <- pls_model(meas, pls_structural(pls_path("A", "B"),
                                          pls_path("B", "C")))
  ft_ok <- pls_fit_test(pls_fit(m_ok, sim, engine = "native"),
                        saturated = "estimated", R = 99L, seed = 1L)
  ft_bad <- pls_fit_test(pls_fit(m_bad, sim, engine = "native"),
                         saturated = "estimated", R = 99L, seed = 1L)
  srmr_ok <- ft_ok$table$estimate[ft_ok$table$measure == "srmr"]
  srmr_bad <- ft_bad$table$estimate[ft_bad$table$measure == "srmr"]
  expect_lt(srmr_ok, srmr_bad)
  expect_equal(ft_bad$table$decision_95[ft_bad$table$measure == "srmr"],
               "reject")
})

test_that("fit test input errors and engine routing are explicit", {
  fit <- soil_fit_fase2()
  expect_error(pls_fit_test(fit, measures = "rmsea"), "measures must contain")
  expect_error(pls_fit_test(fit, engine = "cSEM"), "requires a fit estimated")
  expect_error(pls_fit_test(fit, R = 49L, .foo = 1), "only used on the cSEM route")
})

test_that("CMB full-collinearity VIF matches auxiliary regressions", {
  fit <- soil_fit_fase2()
  cmb <- pls_cmb(fit)
  expect_s3_class(cmb, "plssem_cmb")
  expect_equal(cmb$table$construct, c("SOIL", "NUTR", "YIELD"))
  scores <- fit$native$scores
  r2 <- summary(lm(SOIL ~ NUTR + YIELD, data = scores))$r.squared
  expect_equal(cmb$table$vif[1], 1 / (1 - r2), tolerance = 1e-10)
  expect_true(all(cmb$table$within_threshold == (cmb$table$vif <= 3.3)))
  expect_null(cmb$marker_table)
  expect_true(any(grepl("Harman", cmb$cautions, fixed = TRUE)))
  expect_output(print(cmb), "common method bias")
  pt <- pls_cmb(fit, lang = "pt")
  expect_true(any(grepl("Harman", pt$cautions, fixed = TRUE)))
  expect_error(pls_cmb(fit, threshold = 0.5), "greater than 1")
  expect_error(pls_cmb(fit, marker = "soil_om"), "already used")
  expect_error(pls_cmb(fit, marker = "nope"), "not in the fitted data")
})

test_that("CMB marker detects an induced method factor", {
  set.seed(7); n <- 400
  A <- rnorm(n); B <- 0.5 * A + rnorm(n, 0, sqrt(0.75)); meth <- rnorm(n)
  item <- function(z) 0.7 * z + 0.6 * meth + rnorm(n, 0, 0.5)
  sim <- data.frame(a1 = item(A), a2 = item(A), a3 = item(A),
                    b1 = item(B), b2 = item(B), b3 = item(B),
                    mk1 = 0.8 * meth + rnorm(n, 0, 0.6),
                    mk2 = 0.8 * meth + rnorm(n, 0, 0.6),
                    mk3 = 0.8 * meth + rnorm(n, 0, 0.6))
  ms <- pls_model(
    pls_measurement(pls_reflective("A", paste0("a", 1:3)),
                    pls_reflective("B", paste0("b", 1:3)),
                    pls_reflective("MARKER", paste0("mk", 1:3))),
    pls_structural(pls_path("A", "B")))
  cmb <- pls_cmb(pls_fit(ms, sim, engine = "native"),
                 marker = "MARKER", R = 499L, seed = 1L)
  expect_equal(cmb$table$construct, c("A", "B"))
  expect_equal(cmb$marker_table$construct, "B")
  expect_gt(cmb$marker_table$marker_coefficient, 0.2)
  expect_gt(cmb$marker_table$ci_low, 0)
  expect_gt(cmb$marker_table$delta_r2, 0.05)
  expect_true(is.finite(cmb$marker_table$max_abs_path_change))
  expect_equal(nrow(cmb$path_comparison), 1L)
  # Marker supplied as indicator columns outside the model also works.
  ms2 <- pls_model(
    pls_measurement(pls_reflective("A", paste0("a", 1:3)),
                    pls_reflective("B", paste0("b", 1:3))),
    pls_structural(pls_path("A", "B")))
  cmb2 <- pls_cmb(pls_fit(ms2, sim, engine = "native"),
                  marker = paste0("mk", 1:3), R = 199L, seed = 1L)
  expect_gt(cmb2$marker_table$marker_coefficient, 0.2)
  expect_gt(cmb2$marker_summary$value[1], 0.3)
})

test_that("CTA cross-checks against seminrExtras standardized tetrads", {
  skip_if_not_installed("seminrExtras")
  skip_if_not_installed("seminr")
  fit <- soil_fit_fase2()
  ours <- pls_cta(fit, R = 499L, seed = 1L)
  d <- pls_data("soil_crop")
  mm <- seminr::constructs(
    seminr::composite("SOIL", c("soil_om", "soil_cec", "soil_whc")),
    seminr::composite("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
    seminr::composite("YIELD", c("grain_yield", "biomass", "harvest_index")))
  sm <- seminr::relationships(
    seminr::paths(from = "SOIL", to = c("NUTR", "YIELD")),
    seminr::paths(from = "NUTR", to = "YIELD"))
  sfit <- suppressMessages(seminr::estimate_pls(
    data = d, measurement_model = mm, structural_model = sm))
  theirs <- suppressMessages(seminrExtras::assess_cta(
    sfit, nboot = 499L, seed = 42L))
  sds <- vapply(d[, vapply(d, is.numeric, logical(1))], sd, numeric(1))
  for (cst in c("SOIL", "NUTR", "YIELD")) {
    td <- theirs$tetrad_details[[cst]]
    used <- strsplit(ours$table$indicators_used[ours$table$construct == cst],
                     ", ", fixed = TRUE)[[1]]
    # seminrExtras tetrads are covariance-based: divide by prod of SDs.
    std_est <- td$Estimate / prod(sds[used])
    our_est <- ours$tetrads$estimate[ours$tetrads$construct == cst]
    expect_equal(unname(std_est), our_est, tolerance = 1e-8)
    expect_true(all(abs(td$P_Value -
                          ours$tetrads$p_value[ours$tetrads$construct == cst]) <= 0.15))
  }
})

test_that("fit test cross-checks against cSEM testOMF composite translation", {
  skip_if_not_installed("cSEM")
  fit <- soil_fit_fase2()
  ours <- pls_fit_test(fit, R = 0L)
  d <- pls_data("soil_crop")
  model <- paste0("NUTR ~ SOIL\nYIELD ~ NUTR + SOIL\n",
                  "SOIL <~ soil_om + soil_cec + soil_whc\n",
                  "NUTR <~ leaf_n + leaf_p + leaf_k\n",
                  "YIELD <~ grain_yield + biomass + harvest_index\n")
  out <- cSEM::csem(d, model, .approach_weights = "PLS-PM",
                    .PLS_modes = list(SOIL = "modeA", NUTR = "modeA",
                                      YIELD = "modeA"))
  for (mdl in c("estimated", "saturated")) {
    theirs <- cSEM::testOMF(out, .R = 20L, .seed = 1L,
                            .saturated = identical(mdl, "saturated"))
    stat <- theirs$Test_statistic
    get_ours <- function(ms) ours$table$estimate[ours$table$model == mdl &
                                                   ours$table$measure == ms]
    expect_equal(get_ours("srmr"), unname(stat["SRMR"]), tolerance = 1e-6)
    expect_equal(get_ours("duls"), unname(stat["dL"]), tolerance = 1e-6)
    expect_equal(get_ours("dg"), unname(stat["dG"]), tolerance = 1e-6)
  }
  # Adapter route on a cSEM-backed fit returns the same table shape.
  fit_csem <- pls_fit(fit$model, d, engine = "cSEM", estimator = "PLSc")
  ft <- pls_fit_test(fit_csem, saturated = "estimated", R = 49L, seed = 1L,
                     engine = "cSEM")
  expect_equal(nrow(ft$table), 3L)
  expect_true(all(is.finite(ft$table$hi95)))
  expect_equal(ft$settings$backend_version,
               as.character(packageVersion("cSEM")))
})
