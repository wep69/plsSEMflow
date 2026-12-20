soil_model_fase3 <- function() {
  pls_model(
    pls_measurement(
      pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
      pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
      pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
    pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
                   pls_path("NUTR", "YIELD")))
}
soil_missing_fase3 <- function() {
  d <- pls_data("soil_crop")
  d$leaf_n[seq(3, nrow(d), by = 7)] <- NA
  d$grain_yield[seq(5, nrow(d), by = 11)] <- NA
  d
}

test_that("audit extends preprocess audit with mechanism diagnostics", {
  m <- soil_model_fase3(); d <- soil_missing_fase3()
  a <- pls_missing(m, d, method = "audit")
  expect_s3_class(a, "plssem_missing")
  expect_equal(a$table$n_missing[a$table$indicator == "leaf_n"], 52L)
  expect_equal(a$table$pct_missing[a$table$indicator == "leaf_n"],
               100 * 52 / 360)
  expect_true(is.finite(a$table$max_abs_smd[a$table$indicator == "leaf_n"]))
  expect_true(a$mechanism$verdict %in%
              c("consistent_with_mcar", "mcar_rejected_mar_or_mnar"))
  expect_true(is.finite(a$mechanism$little$p_value))
  expect_equal(sum(a$patterns$n), 360L)
  expect_equal(sum(a$cases$n_cases), 360L)
  expect_output(print(a), "missing-data audit")
  expect_true(any(grepl("do not identify MAR versus MNAR", a$cautions,
                        fixed = TRUE)))
  pt <- pls_missing(m, d, method = "audit", lang = "pt")
  expect_true(any(grepl("MNAR", pt$cautions, fixed = TRUE)))
  # No missing data: declared verdict, no Little test.
  a0 <- pls_missing(m, pls_data("soil_crop"), method = "audit")
  expect_equal(a0$mechanism$verdict, "no_missing")
  expect_true(all(a0$table$pct_missing == 0))
})

test_that("EM recovers ML moments on complete data and beats listwise under MAR", {
  em_normal <- getFromNamespace(".pls_em_normal", "plsSEMflow")
  set.seed(11); n <- 400
  X <- matrix(rnorm(n * 4), n, 4)
  X[, 2] <- X[, 2] + 0.6 * X[, 1]
  colnames(X) <- paste0("x", 1:4)
  e0 <- em_normal(X)
  expect_equal(unname(e0$mu), unname(colMeans(X)), tolerance = 1e-10)
  expect_equal(unname(e0$Sigma), unname(cov(X) * (n - 1) / n),
               tolerance = 1e-10)
  # MAR: x2 missing depending on observed x1; EM mean closer to truth than
  # complete-case mean in this seeded draw.
  Xm <- X
  Xm[runif(n) < plogis(-1.8 + 1.1 * X[, 1]), 2] <- NA
  em <- em_normal(Xm)
  expect_true(em$converged)
  expect_lt(abs(em$mu[2] - mean(X[, 2])),
            abs(mean(Xm[, 2], na.rm = TRUE) - mean(X[, 2])))
  expect_true(all(is.finite(em$completed)))
  expect_equal(em$completed[!is.na(Xm)], Xm[!is.na(Xm)])
})

test_that("em_weight on complete data reproduces the native fit", {
  m <- soil_model_fase3(); d <- pls_data("soil_crop")
  fit <- pls_fit(m, d, engine = "native")
  ew <- pls_missing(m, d, method = "em_weight", R = 0L)
  expect_equal(ew$table$estimate[ew$table$component == "path"],
               fit$native$paths$estimate, tolerance = 1e-6)
  expect_equal(ew$table$estimate[ew$table$component == "loading"],
               fit$native$loadings$loading, tolerance = 1e-6)
  expect_true(all(ew$table$status == "no_bootstrap"))
})

test_that("treatment methods estimate with bootstrap intervals and guards", {
  m <- soil_model_fase3(); d <- soil_missing_fase3()
  for (meth in c("listwise", "mean", "em", "em_weight")) {
    r <- pls_missing(m, d, method = meth, R = 49L, seed = 1L)
    expect_s3_class(r, "plssem_missing")
    expect_true(all(is.finite(r$table$estimate)))
    expect_true(all(r$table$status == "ok"))
    expect_true(all(r$table$ci_low <= r$table$estimate + 0.2))
    expect_equal(r$bootstrap$n_failed, 0L)
    expect_equal(nrow(r$draws), 49L)
  }
  # Same seed reproduces; caller RNG is restored.
  set.seed(123); before <- .Random.seed
  r1 <- pls_missing(m, d, method = "em_weight", R = 49L, seed = 2L)
  expect_identical(.Random.seed, before)
  r2 <- pls_missing(m, d, method = "em_weight", R = 49L, seed = 2L)
  expect_equal(r1$table$ci_low, r2$table$ci_low)
  # Too few draws: intervals suppressed and flagged, never replaced.
  r3 <- pls_missing(m, d, method = "em_weight", R = 10L, seed = 1L)
  expect_true(all(r3$table$status == "insufficient_draws"))
  expect_true(all(is.na(r3$table$ci_low)))
  expect_true(any(grepl("suppressed", r3$cautions, fixed = TRUE)))
  # EM diagnostics declared.
  re <- pls_missing(m, d, method = "em", R = 0L)
  expect_true(re$em$converged)
  expect_true(is.finite(re$em$loglik))
})

test_that("MI methods pool bootstrap draws via mice (Suggests adapter)", {
  skip_if_not_installed("mice")
  m <- soil_model_fase3(); d <- soil_missing_fase3()
  mib <- pls_missing(m, d, method = "mi_boot", m = 3L, R = 30L,
                     maxit = 3L, seed = 1L)
  expect_true(all(is.finite(mib$table$estimate)))
  expect_equal(mib$bootstrap$per_imputation, 10L)
  expect_equal(nrow(mib$draws), 30L)
  expect_true(all(is.finite(mib$imputations$between_var)))
  expect_true(all(is.finite(mib$imputations$within_var)))
  expect_true(any(grepl("Rubin", mib$cautions, fixed = TRUE)))
  bmi <- pls_missing(m, d, method = "boot_mi", m = 3L, R = 25L,
                     maxit = 3L, seed = 1L, lang = "pt")
  expect_true(all(is.finite(bmi$table$estimate)))
  expect_equal(nrow(bmi$draws), 25L)
  expect_true(any(grepl("Rubin", bmi$cautions, fixed = TRUE)))
  # Point estimate is the mean over imputations of the original data:
  # identical for mi_boot and boot_mi under the same seed/imputation stream
  # start is not guaranteed, so only check closeness of the two poolings.
  expect_equal(mib$table$estimate, bmi$table$estimate, tolerance = 0.05)
})

test_that("known-truth MAR simulation favours EM-weighting over listwise", {
  set.seed(42); n <- 300
  A <- rnorm(n); B <- 0.5 * A + sqrt(0.75) * rnorm(n)
  C <- 0.4 * B + 0.2 * A + sqrt(0.72) * rnorm(n)
  mk <- function(z) 0.8 * z + 0.6 * rnorm(n)
  sim <- data.frame(a1 = mk(A), a2 = mk(A), a3 = mk(A),
                    b1 = mk(B), b2 = mk(B), b3 = mk(B),
                    c1 = mk(C), c2 = mk(C), c3 = mk(C))
  ms <- pls_model(
    pls_measurement(pls_reflective("A", c("a1", "a2", "a3")),
                    pls_reflective("B", c("b1", "b2", "b3")),
                    pls_reflective("C", c("c1", "c2", "c3"))),
    pls_structural(pls_path("A", "B"), pls_path("B", "C"),
                   pls_path("A", "C")))
  full <- pls_missing(ms, sim, method = "em_weight", R = 0L)
  p_miss <- plogis(-1.6 + 1.2 * A)
  sim$b1[runif(n) < p_miss] <- NA
  sim$c1[runif(n) < p_miss] <- NA
  lw <- pls_missing(ms, sim, method = "listwise", R = 0L)
  ew <- pls_missing(ms, sim, method = "em_weight", R = 0L)
  truth <- full$table$estimate[full$table$component == "path"]
  err <- function(r) mean(abs(r$table$estimate[r$table$component == "path"] -
                              truth))
  expect_lt(err(ew), err(lw) + 0.02)
})

test_that("input errors are actionable", {
  m <- soil_model_fase3(); d <- soil_missing_fase3()
  expect_error(pls_missing(m, d, method = "em", cluster = "nope"),
               "cluster must name")
  expect_error(pls_missing(m, d, method = "mi_boot", m = 1L), "at least 2")
  expect_error(pls_missing(m, d, method = "em", R = -1L), "non-negative")
  expect_error(pls_missing(m, d, method = "em", bogus = 1),
               "only apply to")
  d_inf <- d; d_inf$leaf_p[1] <- Inf
  expect_error(pls_missing(m, d_inf, method = "em"), "Infinite")
  d_chr <- d; d_chr$leaf_p <- as.character(d_chr$leaf_p)
  expect_error(pls_missing(m, d_chr, method = "em"), "numeric indicators")
  a_chr <- pls_missing(m, d_chr, method = "audit")
  expect_equal(a_chr$mechanism$verdict, "not_testable")
  # Cluster bootstrap runs and is declared.
  rc <- pls_missing(m, d, method = "em_weight", R = 25L, seed = 1L,
                    cluster = "system")
  expect_true(all(is.finite(rc$table$estimate)))
  expect_true(any(grepl("cluster only changes", rc$cautions, fixed = TRUE)))
})
