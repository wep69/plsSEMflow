.nca_soil_fit <- function() {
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

.nca_bounds <- list(
  min = c(soil_om = 0, soil_cec = 0, soil_whc = 0, leaf_n = 0, leaf_p = 0,
          leaf_k = 0, grain_yield = 0, biomass = 0, harvest_index = 0),
  max = c(soil_om = 6, soil_cec = 30, soil_whc = 0.6, leaf_n = 50,
          leaf_p = 6, leaf_k = 30, grain_yield = 10000, biomass = 20000,
          harvest_index = 1))

test_that("CE-FDH and CR-FDH recover the exact diagonal ceiling", {
  sim <- data.frame(x = (0:10) / 10, y = (0:10) / 10)
  m <- pls_model(pls_measurement(pls_reflective("X", "x"),
                                 pls_reflective("Y", "y")),
                 pls_structural(pls_path("X", "Y")))
  out <- pls_nca(pls_fit(m, sim, engine = "native"), "Y", R = 0L)
  expect_s3_class(out, "plssem_nca")
  # Staircase zone on an 11-point diagonal grid is 0.55 of the scope;
  # the CR-FDH line is y = x, whose zone is exactly half the scope.
  expect_equal(out$table$d[out$table$ceiling == "ce_fdh"], 0.55, tolerance = 1e-8)
  expect_equal(out$table$d[out$table$ceiling == "cr_fdh"], 0.50, tolerance = 1e-8)
  bn <- out$bottleneck[out$bottleneck$ceiling == "ce_fdh", ]
  expect_equal(bn$required_percent[bn$outcome_level == 50], 50, tolerance = 1e-8)
  expect_true(all(diff(bn$required_percent) >= 0))
  expect_true(all(is.na(out$table$p_value)))
  expect_true(all(is.na(out$table$necessary)))
})

test_that("known bottleneck simulation recovers necessity and bottleneck", {
  set.seed(7)
  water <- runif(300)
  cap <- 2 + 8 * pmin(water, 0.6) / 0.6
  sim <- data.frame(water = water, yield = cap - rexp(300, rate = 1.5),
                    noise = rnorm(300))
  m <- pls_model(
    pls_measurement(pls_reflective("WATER", "water"),
                    pls_reflective("NOISE", "noise"),
                    pls_reflective("YIELD", "yield")),
    pls_structural(pls_path("WATER", "YIELD"), pls_path("NOISE", "YIELD")))
  out <- pls_nca(pls_fit(m, sim, engine = "native"), "YIELD",
                 R = 199L, seed = 1L, esse = TRUE)
  w <- out$table[out$table$predictor == "WATER" & out$table$ceiling == "ce_fdh", ]
  z <- out$table[out$table$predictor == "NOISE" & out$table$ceiling == "ce_fdh", ]
  expect_gt(w$d, 0.25)
  expect_lt(w$p_value, 0.05)
  expect_true(w$necessary)
  expect_lt(z$d, 0.1)
  expect_false(z$necessary)
  bn <- out$bottleneck[out$bottleneck$predictor == "WATER" &
                         out$bottleneck$ceiling == "ce_fdh", ]
  expect_true(all(diff(bn$required_percent) >= 0))
  # 90% of the observed yield scope needs roughly half the water scope.
  expect_gt(bn$required_percent[bn$outcome_level == 90], 25)
  expect_lt(bn$required_percent[bn$outcome_level == 90], 75)
  expect_equal(bn$required_percent[bn$outcome_level == 0], 0)
  # ESSE: threshold 0 reproduces d; benchmark is t * (1 - log(t)).
  es <- out$esse[out$esse$predictor == "WATER" & out$esse$ceiling == "ce_fdh", ]
  expect_equal(es$d[es$threshold == 0], w$d, tolerance = 1e-10)
  expect_equal(es$benchmark, ifelse(es$threshold > 0,
                                     es$threshold * (1 - log(es$threshold)), 0),
               tolerance = 1e-12)
  expect_true(all(diff(es$n_kept) <= 0))
  expect_equal(es$delta, es$d - es$benchmark, tolerance = 1e-12)
})

test_that("permutation seed is reproducible and RNG state is restored", {
  fit <- .nca_soil_fit()
  a <- pls_nca(fit, "YIELD", R = 99L, seed = 42L)
  b <- pls_nca(fit, "YIELD", R = 99L, seed = 42L)
  expect_identical(a$table$p_value, b$table$p_value)
  set.seed(99); expected <- runif(1)
  set.seed(99); invisible(pls_nca(fit, "YIELD", R = 99L, seed = 1L))
  expect_identical(runif(1), expected)
  expect_true(all(a$table$p_value >= 1 / 100 & a$table$p_value <= 1))
})

test_that("soil_crop NCA defaults, print, and bilingual cautions", {
  fit <- .nca_soil_fit()
  out <- pls_nca(fit, "YIELD", R = 99L, seed = 1L)
  expect_identical(sort(unique(out$table$predictor)), c("NUTR", "SOIL"))
  expect_true(all(out$table$d > 0.1 & out$table$d < 0.3))
  expect_true(all(out$table$necessary))
  expect_output(print(out), "necessary condition")
  pt <- pls_nca(fit, "YIELD", R = 99L, seed = 1L, lang = "pt")
  expect_identical(pt$table, out$table)
  expect_true(any(grepl("Necessidade", pt$cautions)))
  expect_false(any(grepl("Necessidade", out$cautions)))
  expect_identical(out$settings$n_used, 360L)
})

test_that("pls_nca input errors are actionable", {
  fit <- .nca_soil_fit()
  expect_error(pls_nca(fit, "NOPE"), "Available: SOIL, NUTR, YIELD")
  expect_error(pls_nca(fit, "YIELD", predictors = "YIELD"), "cannot also be a predictor")
  expect_error(pls_nca(fit, "YIELD", ceiling = "ols"), "ce_fdh")
  expect_error(pls_nca(fit, "YIELD", R = -1L), "non-negative integer")
  expect_error(pls_nca(fit, "YIELD", steps = 0L), "steps")
  fake <- fit; fake$engine <- "cSEM"
  expect_error(pls_nca(fake, "YIELD"), "converged native fit")
})

test_that("cIPMA combines native IPMA with necessity on soil_crop", {
  fit <- .nca_soil_fit()
  cip <- pls_cipma(fit, "YIELD", scale_min = .nca_bounds$min,
                   scale_max = .nca_bounds$max, R = 99L, seed = 1L)
  expect_s3_class(cip, "plssem_cipma")
  expect_identical(cip$table$predictor, c("SOIL", "NUTR"))
  # Importance is the total effect over all directed routes.
  p <- fit$native$paths
  coef <- function(x, y) p$estimate[p$from == x & p$to == y]
  expect_equal(cip$table$importance_std[cip$table$predictor == "SOIL"],
               coef("SOIL", "YIELD") + coef("SOIL", "NUTR") * coef("NUTR", "YIELD"),
               tolerance = 1e-10)
  expect_true(all(cip$table$performance >= 0 & cip$table$performance <= 100))
  expect_true(all(cip$table$necessary))
  expect_true(all(cip$table$priority %in%
                    c("Top priority", "Bottleneck risk", "Important driver",
                      "Low priority")))
  expect_equal(sum(cip$performance_detail$weight_normalized[
    cip$performance_detail$construct == "SOIL"]), 1, tolerance = 1e-10)
  expect_output(print(cip), "cIPMA")
  pt <- pls_cipma(fit, "YIELD", scale_min = .nca_bounds$min,
                  scale_max = .nca_bounds$max, R = 99L, seed = 1L, lang = "pt")
  expect_identical(pt$table, cip$table)
  expect_true(any(grepl("must-have", pt$cautions)))
})

test_that("cIPMA requires declared theoretical bounds", {
  fit <- .nca_soil_fit()
  expect_error(pls_cipma(fit, "YIELD"), "theoretical indicator bounds")
  expect_error(pls_cipma(fit, "YIELD", scale_min = 1), "theoretical indicator bounds")
  partial <- .nca_bounds$min[-1]
  expect_error(pls_cipma(fit, "YIELD", scale_min = partial,
                         scale_max = .nca_bounds$max), "soil_om")
  expect_error(pls_cipma(fit, "YIELD", scale_min = .nca_bounds$max,
                         scale_max = .nca_bounds$min), "scale_max must exceed")
  expect_error(pls_cipma(fit, "SOIL", predictors = "YIELD",
                         scale_min = .nca_bounds$min,
                         scale_max = .nca_bounds$max), "directed structural path")
})

test_that("NCA/cIPMA agree with seminrExtras within declared tolerances", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  fit <- .nca_soil_fit()
  d <- pls_data("soil_crop")
  mm <- seminr::constructs(
    seminr::composite("SOIL", c("soil_om", "soil_cec", "soil_whc"),
                      weights = seminr::mode_A),
    seminr::composite("NUTR", c("leaf_n", "leaf_p", "leaf_k"),
                      weights = seminr::mode_A),
    seminr::composite("YIELD", c("grain_yield", "biomass", "harvest_index"),
                      weights = seminr::mode_A))
  sm <- seminr::relationships(
    seminr::paths(from = "SOIL", to = "NUTR"),
    seminr::paths(from = c("SOIL", "NUTR"), to = "YIELD"))
  fs <- seminr::estimate_pls(data = d, measurement_model = mm,
                             structural_model = sm)
  expect_lt(max(abs(as.matrix(fit$native$scores) - fs$construct_scores)), 1e-6)
  ext <- seminrExtras::assess_nca(fs, target = "YIELD",
                                  predictors = c("SOIL", "NUTR"),
                                  test.rep = 0, steps = 10, seed = 123)
  ours <- pls_nca(fit, "YIELD", R = 0L, esse = TRUE)
  for (p in c("SOIL", "NUTR")) for (cl in c("ce_fdh", "cr_fdh")) {
    expect_lt(abs(ours$table$d[ours$table$predictor == p &
                                 ours$table$ceiling == cl] -
                    ext$effect_sizes[p, cl]),
              if (cl == "ce_fdh") 1e-6 else 1e-4)
    bn_ours <- ours$bottleneck$required_percent[
      ours$bottleneck$predictor == p & ours$bottleneck$ceiling == cl]
    bn_ext <- ext$bottleneck[[cl]][[p]]
    both <- is.finite(bn_ours) & is.finite(bn_ext)
    expect_lt(max(abs(bn_ours[both] - bn_ext[both])), 0.05)
  }
  esse_ext <- seminrExtras::assess_nca_esse(fs, target = "YIELD",
                                            predictors = c("SOIL", "NUTR"))
  for (p in c("SOIL", "NUTR")) {
    es <- ours$esse[ours$esse$predictor == p & ours$esse$ceiling == "ce_fdh", ]
    expect_lt(max(abs(es$d - esse_ext$effect_sizes[, p])), 1e-4)
    expect_lt(max(abs(es$benchmark - esse_ext$benchmark[, p])), 1e-4)
  }
  # cIPMA on a common Likert scale, where the two bound conventions coincide.
  set.seed(42); n <- 400
  A <- rnorm(n); B <- 0.6 * A + rnorm(n, 0, 0.8)
  C <- 0.5 * B + 0.3 * A + rnorm(n, 0, 0.8)
  item <- function(z) pmin(7, pmax(1, round(4 + 1.2 * z + rnorm(n, 0, 0.7))))
  sim <- data.frame(a1 = item(A), a2 = item(A), a3 = item(A),
                    b1 = item(B), b2 = item(B), b3 = item(B),
                    c1 = item(C), c2 = item(C), c3 = item(C))
  ms <- pls_model(
    pls_measurement(pls_reflective("A", c("a1", "a2", "a3")),
                    pls_reflective("B", c("b1", "b2", "b3")),
                    pls_reflective("C", c("c1", "c2", "c3"))),
    pls_structural(pls_path("A", "B"), pls_path("A", "C"), pls_path("B", "C")))
  cip <- pls_cipma(pls_fit(ms, sim, engine = "native"), "C",
                   scale_min = 1, scale_max = 7, R = 0L)
  mm2 <- seminr::constructs(
    seminr::composite("A", c("a1", "a2", "a3"), weights = seminr::mode_A),
    seminr::composite("B", c("b1", "b2", "b3"), weights = seminr::mode_A),
    seminr::composite("C", c("c1", "c2", "c3"), weights = seminr::mode_A))
  sm2 <- seminr::relationships(seminr::paths(from = "A", to = "B"),
                               seminr::paths(from = c("A", "B"), to = "C"))
  fs2 <- seminr::estimate_pls(data = sim, measurement_model = mm2,
                              structural_model = sm2)
  ext2 <- seminrExtras::assess_cipma(fs2, target = "C", scale_min = 1,
                                     scale_max = 7, nca_test.rep = 0)
  expect_lt(max(abs(cip$table$performance -
                      ext2$performance[cip$table$predictor])), 1e-4)
  expect_lt(max(abs(cip$table$importance_std -
                      ext2$importance_std[cip$table$predictor])), 1e-6)
  expect_lt(max(abs(cip$table$importance_unstd -
                      ext2$importance_unstd[cip$table$predictor])), 1e-4)
})
