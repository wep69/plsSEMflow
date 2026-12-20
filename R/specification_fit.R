# Specification, overall fit, and common method bias ----------------------
# Native implementations from the published definitions: Gudergan, Ringle,
# Wende and Will (2008) confirmatory tetrad analysis (CTA-PLS) with the
# Benjamini-Hochberg correction recommended by Cefis et al. (2025);
# Beran and Srivastava (1985) / Dijkstra and Henseler (2015) bootstrap
# overall-fit test with SRMR, dULS (dL) and dG discrepancies for the
# composite model (confirmatory composite analysis); Kock (2015)
# full-collinearity VIF and the measured latent marker variable (MLMV)
# approach of Chin et al. (2013) for common method bias. No code from GPL
# engines is used; cSEM is only a Suggests adapter/cross-check and
# seminrExtras only a validation cross-check.

.pls_diag_check_native <- function(fit, what) {
  .pls_check_fit(fit)
  if (!identical(fit$engine, "native") || !isTRUE(fit$native$converged))
    .pls_abort(what, " requires a converged native fit (engine = \"native\"); ",
               "external-engine scores are not silently substituted.")
  invisible(TRUE)
}

.pls_diag_validate_R <- function(R, seed, level = NULL) {
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 0 ||
      R != floor(R) || R > .Machine$integer.max)
    .pls_abort("R must be a non-negative integer (0 disables resampling).")
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
                         !is.finite(seed)))
    .pls_abort("seed must be NULL or one finite number.")
  if (!is.null(level) && (!is.numeric(level) || length(level) != 1L ||
                          !is.finite(level) || level <= 0 || level >= 1))
    .pls_abort("level must be between zero and one.")
  as.integer(R)
}

# --- Confirmatory tetrad analysis -------------------------------------------

# Tetrad definitions as pairs of positions in the indicator vector used.
# For a quadruple a<b<c<d the two non-redundant vanishing tetrads under a
# reflective (common-factor) specification are
#   s_ab s_cd - s_ac s_bd   and   s_ab s_cd - s_ad s_bc.
# For a 2+2 borrowed set (a1,a2 focal; b1,b2 donor) only the cross tetrad
#   s_a1b1 s_a2b2 - s_a1b2 s_a2b1
# vanishes (Gudergan et al., 2008, Table 1).
.pls_cta_defs <- function(k, pattern) {
  if (identical(pattern, "cross")) {
    return(list(list(pairs = list(c(1L, 3L), c(2L, 4L), c(1L, 4L), c(2L, 3L)))))
  }
  quads <- utils::combn(k, 4L, simplify = FALSE)
  defs <- list()
  for (q in quads) {
    a <- q[1L]; b <- q[2L]; cc <- q[3L]; d <- q[4L]
    defs[[length(defs) + 1L]] <- list(pairs = list(c(a, b), c(cc, d), c(a, cc), c(b, d)))
    defs[[length(defs) + 1L]] <- list(pairs = list(c(a, b), c(cc, d), c(a, d), c(b, cc)))
  }
  defs
}

.pls_cta_tetrad_values <- function(S, defs, pos) {
  vapply(defs, function(df) {
    pr <- lapply(df$pairs, function(p) S[pos[p[1L]], pos[p[2L]]])
    pr[[1L]] * pr[[2L]] - pr[[3L]] * pr[[4L]]
  }, numeric(1))
}

#' Confirmatory tetrad analysis (CTA-PLS)
#'
#' Tests whether each construct's indicator correlations are consistent with
#' a reflective (common-factor) specification, following Gudergan, Ringle,
#' Wende and Will (2008). Under a reflective specification every vanishing
#' tetrad `s_ab s_cd - s_ac s_bd` (and its non-redundant partner) equals
#' zero in the population. Tetrads are computed on the indicator
#' **correlation** matrix (scale-free; the covariance tetrad is the
#' correlation tetrad times the product of the four indicator standard
#' deviations, so the test is identical). Significance comes from a
#' case bootstrap of the tetrads with a two-sided sign-proportion p-value,
#' corrected within each construct (Benjamini-Hochberg by default, as
#' recommended by Cefis et al., 2025).
#'
#' Constructs with four or more indicators are tested directly. With
#' `borrow = TRUE`, a reflective construct with three indicators borrows one
#' indicator from a structurally adjacent reflective construct (all tetrads
#' then vanish under the null), and a reflective construct with two
#' indicators borrows two indicators from one adjacent construct (only the
#' cross tetrad vanishes). The donor is deterministic: structurally adjacent
#' successors in model order first, then predecessors; the donor's first
#' indicators not already in the focal construct are borrowed. Constructs
#' that cannot be tested are reported as `not_testable` with the reason,
#' never silently dropped.
#'
#' @param fit Converged native fit.
#' @param constructs Construct names to test; default is all constructs.
#' @param borrow Logical; borrow indicators for constructs with 2-3
#'   indicators as described above.
#' @param correction Multiple-testing correction within each construct:
#'   `"BH"` (default), `"bonferroni"`, or `"none"`.
#' @param R Bootstrap replications; `0` reports estimates only.
#' @param seed Optional seed; the caller's RNG state is restored.
#' @param level Confidence level for the percentile interval; the verdict
#'   uses significance level `1 - level` on the adjusted p-values.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @return A `plssem_cta` object: `$table` (one row per construct with the
#'   verdict, unrounded), `$tetrads` (one row per tetrad with estimate,
#'   bootstrap mean/SD, percentile interval, raw and adjusted p-values),
#'   `$borrowing` (donor audit), `$cautions`, and `$settings`.
#' @details Theory comes first: CTA-PLS can reject a reflective
#'   specification, but non-rejection does not prove that a construct is
#'   reflective, and rejection does not prove it is formative (correlated
#'   errors, multidimensionality, or a misspecified donor construct also
#'   produce non-vanishing tetrads). The measurement mode must be justified
#'   theoretically; CTA is a specification check, not a mode selector.
#'   Composite/formative constructs with at least four indicators are tested
#'   on the same tetrads: rejection is the expected outcome when the
#'   indicators do not reflect one common factor. Borrowing requires a
#'   reflective focal construct. Bootstrap p-values are suppressed (with a
#'   caution) when fewer than 20 or fewer than 90% of the replications are
#'   valid for a tetrad.
#' @references
#' Gudergan, S. P., Ringle, C. M., Wende, S., & Will, A. (2008). Confirmatory
#' tetrad analysis in PLS path modeling. Journal of Business Research,
#' 61(12), 1238-1249. doi:10.1016/j.jbusres.2008.02.002
#'
#' Cefis, M., Angelelli, M., Carpita, M., & Ciavolino, E. (2025).
#' Confirmatory tetrad analysis in PLS-SEM: A multiple testing correction
#' perspective. Social Indicators Research.
#' @examples
#' # 1. Agronomic: three indicators per construct, borrowing enabled.
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
#'                  pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' cta <- pls_cta(fit, R = 199L, seed = 1L)
#' cta$table
#' cta$tetrads
#'
#' # 2. Known-truth diagnostic: reflective A vs two-dimensional B.
#' set.seed(7); n <- 400
#' A <- rnorm(n); F1 <- rnorm(n); F2 <- 0.2 * F1 + rnorm(n, 0, sqrt(1 - 0.04))
#' mk <- function(z, l = 0.85) l * z + rnorm(n, 0, sqrt(1 - l^2))
#' sim <- data.frame(a1 = mk(A), a2 = mk(A), a3 = mk(A), a4 = mk(A),
#'                   b1 = mk(F1), b2 = mk(F1), b3 = mk(F2), b4 = mk(F2))
#' ms <- pls_model(
#'   pls_measurement(pls_reflective("A", paste0("a", 1:4)),
#'                   pls_formative("B", paste0("b", 1:4))),
#'   pls_structural(pls_path("A", "B")))
#' cta_sim <- pls_cta(pls_fit(ms, sim, engine = "native"), R = 199L, seed = 1L)
#' cta_sim$table  # A consistent with reflective; B rejected
#'
#' # 3. Integration: measurement assessment beside CTA, in Portuguese.
#' pls_measurement_assess(fit)$reliability
#' cta_pt <- pls_cta(fit, constructs = "SOIL", R = 199L, seed = 1L, lang = "pt")
#' cta_pt$table
#' cta_pt$cautions
#' @export
pls_cta <- function(fit, constructs = NULL, borrow = TRUE,
                    correction = c("BH", "bonferroni", "none"),
                    R = 4999L, seed = NULL, level = 0.95,
                    lang = c("en", "pt")) {
  lang <- match.arg(lang); correction <- match.arg(correction)
  .pls_diag_check_native(fit, "pls_cta()")
  R <- .pls_diag_validate_R(R, seed, level)
  if (!is.logical(borrow) || length(borrow) != 1L || is.na(borrow))
    .pls_abort("borrow must be TRUE or FALSE.")
  cn <- .pls_construct_names(fit$model)
  if (is.null(constructs)) constructs <- cn
  if (!.pls_names_valid(constructs) || anyDuplicated(constructs) ||
      !all(constructs %in% cn))
    .pls_abort("constructs must name distinct constructs of the fitted model. ",
               "Available: ", paste(cn, collapse = ", "), ".")
  alpha <- 1 - level
  tx <- function(en, pt) if (lang == "pt") pt else en
  cs <- fit$model$measurement$constructs; names(cs) <- cn
  paths <- .pls_paths_df(fit$model)
  data_used <- fit$native$data_used
  manifest <- .pls_manifest_names(fit$model)
  X <- as.matrix(data_used[, manifest, drop = FALSE])
  n <- nrow(X)
  S <- stats::cor(X)

  # Resolve the indicator set (and borrowing) per construct.
  plan <- list()
  for (cst in constructs) {
    own <- cs[[cst]]$indicators
    entry <- list(construct = cst, declared_type = cs[[cst]]$type,
                  mode = cs[[cst]]$mode, own = own, used = own,
                  borrowed_from = NA_character_, borrowed = character(),
                  pattern = "all", status = "tested", reason = NA_character_)
    k <- length(own)
    if (k >= 4L) {
      # tested directly
    } else if (!borrow) {
      entry$status <- "not_testable"
      entry$reason <- "fewer than 4 indicators and borrow = FALSE"
    } else if (!identical(cs[[cst]]$type, "reflective")) {
      entry$status <- "not_testable"
      entry$reason <- "borrowing requires a reflective focal construct"
    } else if (k < 2L) {
      entry$status <- "not_testable"
      entry$reason <- "single-indicator construct"
    } else {
      need <- 4L - k
      successors <- cn[cn %in% paths$to[paths$from == cst]]
      predecessors <- cn[cn %in% paths$from[paths$to == cst]]
      adjacent <- unique(c(successors, predecessors))
      donor <- NA_character_; borrowed <- character()
      for (cand in adjacent) {
        if (k == 3L && !identical(cs[[cand]]$type, "reflective")) next
        avail <- setdiff(cs[[cand]]$indicators, own)
        if (length(avail) >= need) {
          donor <- cand; borrowed <- avail[seq_len(need)]; break
        }
      }
      if (is.na(donor)) {
        entry$status <- "not_testable"
        entry$reason <- if (!length(adjacent))
          "no structurally adjacent construct to borrow from" else
          "no adjacent construct can supply the needed borrowed indicator(s)"
      } else {
        entry$borrowed_from <- donor; entry$borrowed <- borrowed
        entry$used <- c(own, borrowed)
        entry$pattern <- if (k == 2L) "cross" else "all"
      }
    }
    if (identical(entry$status, "tested"))
      entry$defs <- .pls_cta_defs(length(entry$used), entry$pattern)
    plan[[cst]] <- entry
  }

  # Point estimates.
  tet_rows <- list()
  for (cst in constructs) {
    e <- plan[[cst]]
    if (!identical(e$status, "tested")) next
    pos <- match(e$used, manifest)
    est <- .pls_cta_tetrad_values(S, e$defs, pos)
    labels <- vapply(e$defs, function(df) {
      nm <- e$used
      sprintf("s(%s,%s)s(%s,%s) - s(%s,%s)s(%s,%s)",
              nm[df$pairs[[1L]][1L]], nm[df$pairs[[1L]][2L]],
              nm[df$pairs[[2L]][1L]], nm[df$pairs[[2L]][2L]],
              nm[df$pairs[[3L]][1L]], nm[df$pairs[[3L]][2L]],
              nm[df$pairs[[4L]][1L]], nm[df$pairs[[4L]][2L]])
    }, character(1))
    tet_rows[[cst]] <- data.frame(
      construct = cst, tetrad = labels, estimate = est,
      boot_mean = NA_real_, boot_sd = NA_real_, ci_low = NA_real_,
      ci_high = NA_real_, p_value = NA_real_, p_adj = NA_real_,
      significant = NA, n_valid = 0L, stringsAsFactors = FALSE)
  }

  # Case bootstrap of the indicator correlation matrix.
  if (R > 0L && length(tet_rows)) {
    st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
    if (!is.null(seed)) set.seed(seed)
    draws <- lapply(tet_rows, function(z) matrix(NA_real_, R, nrow(z)))
    for (r in seq_len(R)) {
      idx <- sample.int(n, n, replace = TRUE)
      Sb <- tryCatch(stats::cor(X[idx, , drop = FALSE]),
                     error = function(e) NULL)
      if (is.null(Sb) || any(!is.finite(Sb))) next
      for (cst in names(tet_rows)) {
        e <- plan[[cst]]
        draws[[cst]][r, ] <- .pls_cta_tetrad_values(
          Sb, e$defs, match(e$used, manifest))
      }
    }
    for (cst in names(tet_rows)) {
      dr <- draws[[cst]]
      for (j in seq_len(ncol(dr))) {
        v <- dr[is.finite(dr[, j]), j]
        tet_rows[[cst]]$n_valid[j] <- length(v)
        if (length(v) >= 20L && length(v) >= 0.9 * R) {
          tet_rows[[cst]]$boot_mean[j] <- mean(v)
          tet_rows[[cst]]$boot_sd[j] <- stats::sd(v)
          qs <- .pls_quantile(v, c((1 - level) / 2, 1 - (1 - level) / 2))
          tet_rows[[cst]]$ci_low[j] <- qs[1L]
          tet_rows[[cst]]$ci_high[j] <- qs[2L]
          tet_rows[[cst]]$p_value[j] <- min(1, 2 * (min(sum(v <= 0), sum(v >= 0)) + 1) /
                                              (length(v) + 1))
        }
      }
    }
  }
  for (cst in names(tet_rows)) {
    p <- tet_rows[[cst]]$p_value
    ok <- is.finite(p)
    adj <- rep(NA_real_, length(p))
    if (any(ok)) adj[ok] <- switch(correction,
                                   BH = stats::p.adjust(p[ok], "BH"),
                                   bonferroni = stats::p.adjust(p[ok], "bonferroni"),
                                   none = p[ok])
    tet_rows[[cst]]$p_adj <- adj
    tet_rows[[cst]]$significant <- ifelse(is.finite(adj), adj < alpha, NA)
  }
  tetrads <- if (length(tet_rows)) {
    z <- do.call(rbind, tet_rows); rownames(z) <- NULL; z
  } else {
    data.frame(construct = character(), tetrad = character(),
               estimate = numeric(), boot_mean = numeric(), boot_sd = numeric(),
               ci_low = numeric(), ci_high = numeric(), p_value = numeric(),
               p_adj = numeric(), significant = logical(), n_valid = integer(),
               stringsAsFactors = FALSE)
  }

  rows <- lapply(constructs, function(cst) {
    e <- plan[[cst]]
    tt <- tetrads[tetrads$construct == cst, , drop = FALSE]
    verdict <- if (!identical(e$status, "tested")) "not_testable"
      else if (!nrow(tt) || all(!is.finite(tt$p_adj))) NA_character_
      else if (any(tt$significant %in% TRUE)) "reflective_rejected"
      else "reflective_consistent"
    data.frame(construct = cst, declared_type = e$declared_type, mode = e$mode,
               n_indicators = length(e$own),
               borrowed_from = e$borrowed_from, n_borrowed = length(e$borrowed),
               indicators_used = paste(e$used, collapse = ", "),
               n_tetrads = nrow(tt),
               n_significant = if (nrow(tt)) sum(tt$significant %in% TRUE) else 0L,
               min_p_adj = if (nrow(tt) && any(is.finite(tt$p_adj)))
                 min(tt$p_adj[is.finite(tt$p_adj)]) else NA_real_,
               verdict = verdict, status = e$status,
               reason = e$reason, stringsAsFactors = FALSE)
  })
  table <- do.call(rbind, rows); rownames(table) <- NULL
  borrowing <- do.call(rbind, lapply(constructs, function(cst) {
    e <- plan[[cst]]
    data.frame(construct = cst, donor = e$borrowed_from,
               borrowed_indicators = paste(e$borrowed, collapse = ", "),
               pattern = if (length(e$borrowed)) e$pattern else NA_character_,
               stringsAsFactors = FALSE)
  }))
  rownames(borrowing) <- NULL

  cautions <- c(
    tx("Theory first: CTA-PLS checks a reflective specification, it does not choose the measurement mode. Non-rejection does not prove a construct is reflective and rejection does not prove it is formative.",
       "Teoria primeiro: o CTA-PLS verifica uma especifica\u00e7\u00e3o reflexiva, n\u00e3o escolhe o modo de mensura\u00e7\u00e3o. N\u00e3o rejeitar n\u00e3o prova que o construto \u00e9 reflexivo e rejeitar n\u00e3o prova que \u00e9 formativo."),
    tx("Non-vanishing tetrads also arise from correlated errors, multidimensionality, or a misspecified donor construct when indicators are borrowed.",
       "T\u00e9tradas n\u00e3o nulas tamb\u00e9m surgem de erros correlacionados, multidimensionalidade ou construto doador mal especificado quando h\u00e1 empr\u00e9stimo de indicadores."),
    tx("Tetrads are computed on indicator correlations (scale-free); the verdict uses adjusted bootstrap p-values, not the unadjusted percentile intervals.",
       "As t\u00e9tradas s\u00e3o calculadas sobre correla\u00e7\u00f5es dos indicadores (sem escala); o veredito usa valores-p bootstrap ajustados, n\u00e3o os intervalos percentis sem ajuste."))
  if (any(table$status == "not_testable"))
    cautions <- c(cautions, tx(
      "At least one construct was not testable (see the reason column); its measurement mode rests on theory alone.",
      "Ao menos um construto n\u00e3o foi test\u00e1vel (veja a coluna reason); seu modo de mensura\u00e7\u00e3o repousa apenas na teoria."))
  if (any(table$n_borrowed > 0L))
    cautions <- c(cautions, tx(
      "Borrowed-indicator tetrads assume the donor construct is correctly specified and structurally adjacent; a different donor can change the verdict.",
      "T\u00e9tradas com indicadores emprestados sup\u00f5em o construto doador bem especificado e estruturalmente adjacente; outro doador pode mudar o veredito."))
  if (R == 0L)
    cautions <- c(cautions, tx(
      "Bootstrap disabled (R = 0): tetrad estimates only, no p-values or verdicts.",
      "Bootstrap desativado (R = 0): apenas estimativas das t\u00e9tradas, sem valores-p ou vereditos."))
  else if (R < 999L)
    cautions <- c(cautions, tx(
      "Few bootstrap replications; assess p-value stability before reporting (4999 is the default).",
      "Poucas r\u00e9plicas bootstrap; avalie a estabilidade do valor-p antes de relatar (o padr\u00e3o \u00e9 4999)."))
  if (nrow(tetrads) && any(tetrads$n_valid < 0.9 * max(R, 1L)) && R > 0L)
    cautions <- c(cautions, tx(
      "Some tetrads had fewer than 90% valid bootstrap replications; their p-values and intervals are suppressed.",
      "Algumas t\u00e9tradas tiveram menos de 90% de r\u00e9plicas bootstrap v\u00e1lidas; seus valores-p e intervalos foram suprimidos."))
  if (n < 200L)
    cautions <- c(cautions, tx(
      "Fewer than 200 observations: tetrad tests have low power and unstable bootstrap distributions.",
      "Menos de 200 observa\u00e7\u00f5es: testes de t\u00e9tradas t\u00eam baixo poder e distribui\u00e7\u00f5es bootstrap inst\u00e1veis."))

  structure(list(
    table = table, tetrads = tetrads, borrowing = borrowing,
    cautions = cautions,
    settings = list(constructs = constructs, borrow = borrow,
                    correction = correction, R = R, seed = seed, level = level,
                    alpha = alpha, lang = lang, engine = fit$engine,
                    n_used = n, basis = "indicator correlation matrix",
                    p_value = "two-sided bootstrap sign proportion with +1 correction")),
    class = "plssem_cta")
}

#' Print a confirmatory tetrad analysis
#'
#' @param x A `plssem_cta` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "YIELD")))
#' print(pls_cta(pls_fit(m, d, engine = "native"), R = 199L, seed = 1L))
#' @export
print.plssem_cta <- function(x, ...) {
  cat("<plsSEMflow confirmatory tetrad analysis (CTA-PLS)>\n")
  cat("Constructs:", paste(x$settings$constructs, collapse = ", "),
      "| R =", x$settings$R, "| correction =", x$settings$correction,
      "| n =", x$settings$n_used, "\n")
  print(x$table, row.names = FALSE)
  invisible(x)
}

# --- Bootstrap overall model fit test ---------------------------------------

.pls_fit_discrepancies <- function(S, Sigma, measures) {
  r <- S - Sigma; p <- nrow(S)
  out <- stats::setNames(rep(NA_real_, length(measures)), measures)
  if ("srmr" %in% measures)
    out[["srmr"]] <- sqrt(sum(r[lower.tri(r, diag = TRUE)]^2) / (p * (p + 1) / 2))
  if ("duls" %in% measures)
    out[["duls"]] <- sum(r[lower.tri(r)]^2)
  if ("dg" %in% measures) {
    ev <- tryCatch(eigen(solve(S, Sigma), only.values = TRUE)$values,
                   error = function(e) NULL)
    if (!is.null(ev) && all(is.finite(ev)) && all(ev > 0))
      out[["dg"]] <- 0.5 * sum(log10(ev)^2)
  }
  out
}

# Model-implied indicator correlation matrix for the composite
# representation estimated by the native engine (confirmatory composite
# analysis): within-block correlations are unrestricted (equal to the
# empirical ones) and cross-block correlations are restricted to
# lambda_i * Phi_ab * lambda_j, with lambda the score loadings. Phi is
# either the empirical score correlation matrix (saturated structural
# model) or the correlation matrix implied by the estimated paths
# (estimated structural model).
.pls_fit_implied <- function(model, native, S, saturated_model) {
  cn <- .pls_construct_names(model)
  cs <- model$measurement$constructs; names(cs) <- cn
  manifest <- rownames(S)
  owner <- character(length(manifest)); names(owner) <- manifest
  for (cst in cn) {
    dup <- cs[[cst]]$indicators[owner[cs[[cst]]$indicators] != ""]
    if (length(dup))
      .pls_abort("Indicator(s) assigned to more than one construct (",
                 paste(unique(dup), collapse = ", "),
                 "); the model-implied correlation matrix is ambiguous.")
    owner[cs[[cst]]$indicators] <- cst
  }
  lam <- native$loadings$loading[match(paste(owner, manifest),
                                       paste(native$loadings$construct,
                                             native$loadings$indicator))]
  if (any(!is.finite(lam)))
    .pls_abort("Non-finite loadings; the model-implied matrix is undefined.")
  scores <- as.matrix(native$scores[, cn, drop = FALSE])
  Phi_sat <- stats::cor(scores)
  if (saturated_model) {
    Phi <- Phi_sat
  } else {
    J <- length(cn)
    B <- matrix(0, J, J, dimnames = list(cn, cn))  # B[to, from]
    paths <- native$paths
    if (nrow(paths))
      for (i in seq_len(nrow(paths))) B[paths$to[i], paths$from[i]] <- paths$estimate[i]
    endogenous <- cn %in% unique(paths$to)
    Psi <- matrix(0, J, J, dimnames = list(cn, cn))
    exo <- cn[!endogenous]
    if (length(exo)) Psi[exo, exo] <- Phi_sat[exo, exo, drop = FALSE]
    for (cst in cn[endogenous]) {
      r2 <- native$r2[[cst]]
      if (!is.finite(r2) || r2 >= 1)
        .pls_abort("Residual variance for construct '", cst,
                   "' is undefined or non-positive; the estimated model-implied matrix cannot be built.")
      Psi[cst, cst] <- 1 - r2
    }
    IB_inv <- tryCatch(solve(diag(J) - B), error = function(e) NULL)
    if (is.null(IB_inv))
      .pls_abort("The structural coefficient matrix is singular; the estimated model-implied matrix cannot be built.")
    Phi <- IB_inv %*% Psi %*% t(IB_inv)
    d <- sqrt(diag(Phi))
    if (any(!is.finite(d)) || any(d <= 0))
      .pls_abort("The estimated construct covariance matrix is not positive on the diagonal.")
    Phi <- Phi / outer(d, d)
    dimnames(Phi) <- list(cn, cn)
  }
  Sigma <- outer(lam, lam) * Phi[owner, owner]
  same <- outer(owner, owner, "==")
  Sigma[same] <- S[same]
  diag(Sigma) <- 1
  dimnames(Sigma) <- dimnames(S)
  list(Sigma = Sigma, Phi = Phi, loadings = stats::setNames(lam, manifest),
       owner = owner)
}

.pls_sqrtm_sym <- function(M, inverse = FALSE) {
  ee <- eigen((M + t(M)) / 2, symmetric = TRUE)
  if (any(!is.finite(ee$values)) || min(ee$values) <= 1e-10)
    .pls_abort("A correlation matrix in the Bollen-Stine transformation is ",
               "singular or near-singular (minimum eigenvalue ",
               format(min(ee$values), digits = 3),
               "); the bootstrap reference distribution is undefined.")
  vals <- if (inverse) 1 / sqrt(ee$values) else sqrt(ee$values)
  ee$vectors %*% diag(vals, length(vals)) %*% t(ee$vectors)
}

#' Bootstrap test of overall model fit (SRMR, dULS, dG)
#'
#' Computes the SRMR, squared Euclidean distance dULS (dL), and geodesic
#' distance dG between the empirical indicator correlation matrix and the
#' model-implied matrix, and tests them against bootstrap reference
#' quantiles HI95/HI99 following Beran and Srivastava (1985) as brought to
#' PLS path modeling by Dijkstra and Henseler (2015). Both the
#' **estimated** structural model (construct correlations implied by the
#' estimated paths) and the **saturated** structural model (construct
#' correlations free) are reported explicitly by default, so structural
#' misspecification can be separated from measurement/composite
#' misspecification.
#'
#' The native route tests the composite representation that the native
#' engine estimates (confirmatory composite analysis): within-block
#' indicator correlations are unrestricted and cross-block correlations are
#' restricted to `lambda_i * Phi_ab * lambda_j` with `lambda` the score
#' loadings. The Bollen-Stine bootstrap transforms the standardized data so
#' their correlation matrix equals the model-implied matrix, resamples
#' cases, re-estimates the native model, and recomputes the discrepancies;
#' HI95/HI99 are the 0.95/0.99 quantiles of that reference distribution and
#' the model is rejected for a measure when the observed discrepancy
#' exceeds the quantile. dG uses the base-10 logarithm convention,
#' `0.5 * sum(log10(eigenvalues of S^-1 Sigma)^2)`, matching cSEM.
#'
#' With `engine = "cSEM"` the fit must have been estimated with
#' `engine = "cSEM"` and the test is delegated to `cSEM::testOMF()` (via
#' Suggests), extracting the same table; use that route for a common-factor
#' (PLSc) representation, e.g. `pls_fit(..., engine = "cSEM",
#' estimator = "PLSc")` with reflective constructs. The existing cSEM
#' passthrough in [pls_assess()] is unchanged.
#'
#' @param fit Converged native fit (`engine = "native"`) or cSEM-backed fit
#'   (`engine = "cSEM"`).
#' @param measures Discrepancies to report: any of `"srmr"`, `"duls"`
#'   (alias `"dl"`), and `"dg"`.
#' @param saturated Which structural model(s) to test: `"both"` (default),
#'   `"estimated"`, or `"saturated"`.
#' @param R Bootstrap replications; `0` reports point discrepancies only
#'   (native route only).
#' @param seed Optional seed; the caller's RNG state is restored on the
#'   native route.
#' @param engine `"native"` (default) or `"cSEM"` adapter route.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @param ... Additional arguments passed to `cSEM::testOMF()` on the cSEM
#'   route (`.alpha`, `.R`, `.seed`, and `.saturated` are set by this
#'   function and must not be repeated).
#' @return A `plssem_fit_test` object: `$table` (one row per model and
#'   measure with estimate, HI95, HI99, decisions, and valid-replication
#'   counts; unrounded), `$implied` (empirical and model-implied correlation
#'   matrices and construct correlation matrices; native route),
#'   `$bootstrap` (reference draws), `$backend` (raw cSEM results on the
#'   cSEM route), `$cautions`, and `$settings`.
#' @details Never judge fit by an isolated SRMR < 0.08 rule: that cutoff was
#'   not derived for composite models and ignores sample size and model
#'   size. The bootstrap quantiles are the decision basis here, and even
#'   they test exact fit of the stated representation, not substantive
#'   adequacy. The native route does not test a common-factor
#'   representation: reflective constructs are estimated as composites by
#'   the native engine, so use the cSEM/PLSc route when the common-factor
#'   representation is the claim. HI99 needs many replications to be stable
#'   (the default `R = 499` is a minimum; 999 or more is preferable).
#'   Quantiles are suppressed, with a caution, when fewer than 20 or fewer
#'   than 90% of the replications are valid.
#' @references
#' Beran, R., & Srivastava, M. S. (1985). Bootstrap tests and confidence
#' regions for functions of a covariance matrix. Annals of Statistics,
#' 13(1), 95-115. doi:10.1214/aos/1176346579
#'
#' Dijkstra, T. K., & Henseler, J. (2015). Consistent and asymptotically
#' normal PLS estimators for linear structural equations. Computational
#' Statistics & Data Analysis, 81, 10-23. doi:10.1016/j.csda.2014.07.008
#'
#' Henseler, J., Hubona, G., & Ray, P. A. (2016). Using PLS path modeling in
#' new technology research: Updated guidelines. Industrial Management &
#' Data Systems, 116(1), 2-20. doi:10.1108/IMDS-09-2015-0382
#' @examples
#' # 1. Agronomic: estimated vs saturated structural model.
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' ft <- pls_fit_test(fit, R = 49L, seed = 1L)  # illustration; use R >= 499
#' ft$table
#'
#' # 2. Known-truth diagnostic: correct vs misspecified structural model.
#' set.seed(7); n <- 400
#' A <- rnorm(n); B <- 0.5 * A + rnorm(n, 0, sqrt(0.75))
#' C <- 0.5 * B + 0.4 * A + rnorm(n, 0, 0.8)
#' mk <- function(z) 0.8 * z + rnorm(n, 0, 0.6)
#' sim <- data.frame(a1 = mk(A), a2 = mk(A), a3 = mk(A),
#'                   b1 = mk(B), b2 = mk(B), b3 = mk(B),
#'                   c1 = mk(C), c2 = mk(C), c3 = mk(C))
#' meas <- pls_measurement(pls_reflective("A", paste0("a", 1:3)),
#'                         pls_reflective("B", paste0("b", 1:3)),
#'                         pls_reflective("C", paste0("c", 1:3)))
#' m_ok <- pls_model(meas, pls_structural(pls_path("A", "B"),
#'                                        pls_path("A", "C"), pls_path("B", "C")))
#' m_bad <- pls_model(meas, pls_structural(pls_path("A", "B"),
#'                                         pls_path("B", "C")))  # A -> C omitted
#' pls_fit_test(pls_fit(m_ok, sim, engine = "native"),
#'              saturated = "estimated", R = 49L, seed = 1L)$table
#' pls_fit_test(pls_fit(m_bad, sim, engine = "native"),
#'              saturated = "estimated", R = 49L, seed = 1L)$table
#'
#' # 3. Integration: assessment beside the fit test, in Portuguese.
#' pls_assess(fit)$structural$r2
#' ft_pt <- pls_fit_test(fit, measures = "srmr", saturated = "estimated",
#'                       R = 49L, seed = 1L, lang = "pt")
#' ft_pt$table
#' ft_pt$cautions
#' @export
pls_fit_test <- function(fit, measures = c("srmr", "duls", "dg"),
                         saturated = c("both", "estimated", "saturated"),
                         R = 499L, seed = NULL,
                         engine = c("native", "cSEM"),
                         lang = c("en", "pt"), ...) {
  lang <- match.arg(lang); engine <- match.arg(engine)
  saturated <- match.arg(saturated)
  .pls_check_fit(fit)
  R <- .pls_diag_validate_R(R, seed)
  if (!is.character(measures) || !length(measures) || anyNA(measures))
    .pls_abort("measures must contain \"srmr\", \"duls\" (or \"dl\"), and/or \"dg\".")
  measures <- tolower(measures)
  measures[measures == "dl"] <- "duls"
  if (anyDuplicated(measures) || !all(measures %in% c("srmr", "duls", "dg")))
    .pls_abort("measures must contain \"srmr\", \"duls\" (or \"dl\"), and/or \"dg\" without duplicates.")
  models <- switch(saturated, both = c("estimated", "saturated"),
                   estimated = "estimated", saturated = "saturated")
  tx <- function(en, pt) if (lang == "pt") pt else en
  dots <- list(...)

  cautions <- c(
    tx("Never judge fit by an isolated SRMR < 0.08 rule: that cutoff was not derived for composite models. The bootstrap HI95/HI99 quantiles are the decision basis here.",
       "Nunca julgue o ajuste pela regra isolada SRMR < 0,08: esse corte n\u00e3o foi derivado para modelos de comp\u00f3sitos. Os quantis bootstrap HI95/HI99 s\u00e3o a base de decis\u00e3o aqui."),
    tx("The estimated and saturated structural models answer different questions: rejection of the estimated model with non-rejection of the saturated model points to the structural restrictions; rejection of both points to the measurement/composite restrictions.",
       "Os modelos estruturais estimado e saturado respondem a perguntas diferentes: rejeitar o estimado sem rejeitar o saturado aponta para as restri\u00e7\u00f5es estruturais; rejeitar ambos aponta para as restri\u00e7\u00f5es de mensura\u00e7\u00e3o/comp\u00f3sito."),
    tx("Exact-fit rejection is not substantive inadequacy, and non-rejection is not proof that the model is correct; report the discrepancies with their quantiles.",
       "Rejeitar o ajuste exato n\u00e3o \u00e9 inadequ\u00e2ncia substantiva, e n\u00e3o rejeitar n\u00e3o prova que o modelo est\u00e1 correto; relate as discrep\u00e2ncias com seus quantis."))

  if (identical(engine, "cSEM")) {
    if (!identical(fit$engine, "cSEM"))
      .pls_abort("engine = \"cSEM\" requires a fit estimated with engine = \"cSEM\" ",
                 "(use estimator = \"PLSc\" for a common-factor representation); ",
                 "the native fit is not silently re-estimated in another representation.")
    .pls_require("cSEM", "for the cSEM overall-fit test adapter.")
    if (R < 1L)
      .pls_abort("R must be at least 1 on the cSEM route (cSEM::testOMF() always bootstraps).")
    if (any(c(".alpha", ".R", ".seed", ".saturated") %in% names(dots)))
      .pls_abort("Do not pass .alpha, .R, .seed, or .saturated via ...; they are set by pls_fit_test().")
    rows <- list(); backend <- list(); draws <- list()
    for (mdl in models) {
      res <- do.call(cSEM::testOMF,
                     c(list(fit$backend, .alpha = c(0.05, 0.01), .R = R,
                            .seed = seed, .saturated = identical(mdl, "saturated")),
                       dots))
      backend[[mdl]] <- res
      stat <- res$Test_statistic
      crit <- res$Critical_value
      dec <- res$Decision
      name_map <- c(srmr = "SRMR", duls = "dL", dg = "dG")
      boot_vals <- res$Information$Bootstrap_values
      n_adm <- res$Information$Number_admissibles %||% length(boot_vals)
      dm <- matrix(NA_real_, length(boot_vals), length(measures),
                   dimnames = list(NULL, measures))
      for (i in seq_along(boot_vals))
        for (ms in measures)
          if (name_map[[ms]] %in% names(boot_vals[[i]]))
            dm[i, ms] <- unname(boot_vals[[i]][name_map[[ms]]])
      draws[[mdl]] <- dm
      for (ms in measures) {
        nm <- name_map[[ms]]
        hi95 <- if (nm %in% rownames(crit) && "95%" %in% colnames(crit))
          crit[nm, "95%"] else NA_real_
        hi99 <- if (nm %in% rownames(crit) && "99%" %in% colnames(crit))
          crit[nm, "99%"] else NA_real_
        rows[[length(rows) + 1L]] <- data.frame(
          model = mdl, measure = ms, estimate = unname(stat[nm]),
          hi95 = hi95, hi99 = hi99,
          decision_95 = if (is.finite(hi95))
            ifelse(unname(stat[nm]) > hi95, "reject", "do_not_reject") else NA_character_,
          decision_99 = if (is.finite(hi99))
            ifelse(unname(stat[nm]) > hi99, "reject", "do_not_reject") else NA_character_,
          n_valid = as.integer(n_adm), valid_fraction = n_adm / R,
          stringsAsFactors = FALSE)
      }
    }
    table <- do.call(rbind, rows); rownames(table) <- NULL
    cautions <- c(cautions, tx(
      "cSEM route: the representation (composite vs common factor, PLSc or not) is the one chosen at estimation; cSEM drops inadmissible bootstrap replications by default.",
      "Rota cSEM: a representa\u00e7\u00e3o (comp\u00f3sito vs fator comum, PLSc ou n\u00e3o) \u00e9 a escolhida na estima\u00e7\u00e3o; o cSEM descarta r\u00e9plicas bootstrap inadmiss\u00edveis por padr\u00e3o."))
    if (R < 499L)
      cautions <- c(cautions, tx(
        "Few bootstrap replications; HI99 in particular is unstable (use R >= 499, preferably 999).",
        "Poucas r\u00e9plicas bootstrap; HI99 em particular \u00e9 inst\u00e1vel (use R >= 499, preferencialmente 999)."))
    return(structure(list(
      table = table, implied = NULL, bootstrap = draws, backend = backend,
      cautions = cautions,
      settings = list(measures = measures, saturated = saturated, models = models,
                      R = R, seed = seed, engine = engine, lang = lang,
                      estimator = fit$estimator,
                      backend_version = as.character(utils::packageVersion("cSEM")),
                      representation = "as estimated by cSEM (see fit$estimator)")),
      class = "plssem_fit_test"))
  }

  if (length(dots))
    .pls_abort("... is only used on the cSEM route (engine = \"cSEM\").")
  .pls_diag_check_native(fit, "pls_fit_test()")
  manifest <- .pls_manifest_names(fit$model)
  data_used <- fit$native$data_used
  X <- as.matrix(data_used[, manifest, drop = FALSE])
  n <- nrow(X)
  S <- stats::cor(X)
  implied <- list(empirical = S)
  rows <- list(); draws <- list()
  any_suppressed <- FALSE
  for (mdl in models) {
    imp <- .pls_fit_implied(fit$model, fit$native, S, identical(mdl, "saturated"))
    implied[[paste0("sigma_", mdl)]] <- imp$Sigma
    implied[[paste0("phi_", mdl)]] <- imp$Phi
    est <- .pls_fit_discrepancies(S, imp$Sigma, measures)
    dm <- matrix(NA_real_, max(R, 0L), length(measures),
                 dimnames = list(NULL, measures))
    if (R > 0L) {
      Z <- scale(X)
      Zt <- Z %*% .pls_sqrtm_sym(S, inverse = TRUE) %*% .pls_sqrtm_sym(imp$Sigma)
      colnames(Zt) <- manifest
      st <- .pls_rng_save()
      if (!is.null(seed)) set.seed(seed)
      for (r in seq_len(R)) {
        idx <- sample.int(n, n, replace = TRUE)
        boot_data <- as.data.frame(Zt[idx, , drop = FALSE])
        native_b <- tryCatch(
          do.call(.pls_native_fit,
                  c(list(model = fit$model, data = boot_data),
                    fit$native$settings)),
          error = function(e) NULL, warning = function(w) NULL)
        if (is.null(native_b) || !isTRUE(native_b$converged)) next
        Sb <- tryCatch(stats::cor(as.matrix(boot_data)), error = function(e) NULL)
        if (is.null(Sb) || any(!is.finite(Sb))) next
        imp_b <- tryCatch(.pls_fit_implied(fit$model, native_b, Sb,
                                           identical(mdl, "saturated")),
                          error = function(e) NULL)
        if (is.null(imp_b)) next
        dm[r, ] <- .pls_fit_discrepancies(Sb, imp_b$Sigma, measures)
      }
      .pls_rng_restore(st)
    }
    draws[[mdl]] <- dm
    for (ms in measures) {
      v <- if (R > 0L) dm[is.finite(dm[, ms]), ms] else numeric()
      ok <- R > 0L && length(v) >= 20L && length(v) >= 0.9 * R
      if (R > 0L && !ok) any_suppressed <- TRUE
      hi <- if (ok) .pls_quantile(v, c(0.95, 0.99)) else c(NA_real_, NA_real_)
      rows[[length(rows) + 1L]] <- data.frame(
        model = mdl, measure = ms, estimate = unname(est[ms]),
        hi95 = hi[1L], hi99 = hi[2L],
        decision_95 = if (is.finite(hi[1L]))
          ifelse(est[ms] > hi[1L], "reject", "do_not_reject") else NA_character_,
        decision_99 = if (is.finite(hi[2L]))
          ifelse(est[ms] > hi[2L], "reject", "do_not_reject") else NA_character_,
        n_valid = length(v),
        valid_fraction = if (R > 0L) length(v) / R else NA_real_,
        stringsAsFactors = FALSE)
    }
  }
  table <- do.call(rbind, rows); rownames(table) <- NULL
  cautions <- c(cautions, tx(
    "Native route: the tested representation is the composite model the native engine estimates (within-block correlations unrestricted). For a common-factor claim use engine = \"cSEM\" with a PLSc fit.",
    "Rota nativa: a representa\u00e7\u00e3o testada \u00e9 o modelo de comp\u00f3sitos que o motor nativo estima (correla\u00e7\u00f5es dentro do bloco livres). Para uma afirma\u00e7\u00e3o de fator comum use engine = \"cSEM\" com um ajuste PLSc."))
  if (R == 0L)
    cautions <- c(cautions, tx(
      "Bootstrap disabled (R = 0): point discrepancies only, no HI95/HI99 or decisions.",
      "Bootstrap desativado (R = 0): apenas discrep\u00e2ncias pontuais, sem HI95/HI99 ou decis\u00f5es."))
  else if (R < 499L)
    cautions <- c(cautions, tx(
      "Few bootstrap replications; HI99 in particular is unstable (use R >= 499, preferably 999).",
      "Poucas r\u00e9plicas bootstrap; HI99 em particular \u00e9 inst\u00e1vel (use R >= 499, preferencialmente 999)."))
  if (any_suppressed)
    cautions <- c(cautions, tx(
      "Some measures had fewer than 20 or fewer than 90% valid bootstrap replications; their HI95/HI99 and decisions are suppressed.",
      "Algumas medidas tiveram menos de 20 ou menos de 90% de r\u00e9plicas bootstrap v\u00e1lidas; seus HI95/HI99 e decis\u00f5es foram suprimidos."))
  if (n < 100L)
    cautions <- c(cautions, tx(
      "Fewer than 100 observations: overall-fit discrepancies and their bootstrap quantiles are unstable.",
      "Menos de 100 observa\u00e7\u00f5es: discrep\u00e2ncias de ajuste global e seus quantis bootstrap s\u00e3o inst\u00e1veis."))

  structure(list(
    table = table, implied = implied, bootstrap = draws, backend = NULL,
    cautions = cautions,
    settings = list(measures = measures, saturated = saturated, models = models,
                    R = R, seed = seed, engine = engine, lang = lang,
                    n_used = n,
                    representation = "composite (native PLS-PM; within-block correlations unrestricted)",
                    bootstrap = "Bollen-Stine transformation, case resampling, native refit",
                    dg_log_base = 10)),
    class = "plssem_fit_test")
}

#' Print a bootstrap overall model fit test
#'
#' @param x A `plssem_fit_test` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "YIELD")))
#' print(pls_fit_test(pls_fit(m, d, engine = "native"), R = 49L, seed = 1L))
#' @export
print.plssem_fit_test <- function(x, ...) {
  cat("<plsSEMflow bootstrap overall model fit test>\n")
  cat("Engine:", x$settings$engine, "| Models:",
      paste(x$settings$models, collapse = ", "), "| R =", x$settings$R, "\n")
  print(x$table, row.names = FALSE)
  invisible(x)
}

# --- Common method bias -----------------------------------------------------

.pls_cmb_ols <- function(y, X) {
  X <- as.matrix(X)
  design <- cbind(1, X)
  fit <- stats::lm.fit(design, y)
  if (fit$rank < ncol(design)) return(NULL)
  resid <- fit$residuals
  dof <- length(y) - fit$rank
  if (dof <= 0L) return(NULL)
  sigma2 <- sum(resid^2) / dof
  XtX_inv <- tryCatch(solve(crossprod(design)), error = function(e) NULL)
  if (is.null(XtX_inv)) return(NULL)
  se <- sqrt(pmax(diag(XtX_inv) * sigma2, 0))
  tss <- sum((y - mean(y))^2)
  list(coefficients = fit$coefficients, se = se,
       r2 = if (tss > 0) 1 - sum(resid^2) / tss else NA_real_, dof = dof)
}

#' Common method bias diagnostics (full-collinearity VIF and MLMV)
#'
#' Screens for common method bias (CMB) with two complementary diagnostics.
#' First, the full-collinearity variance inflation factor of Kock (2015):
#' each substantive construct score is regressed on all other substantive
#' construct scores, and a VIF at or below the threshold (default 3.3) is
#' taken as evidence against a single method factor dominating the
#' constructs. Second, when a measured latent marker variable (MLMV) is
#' supplied, following Chin et al. (2013): the marker score is added as a
#' predictor of every endogenous substantive construct in fixed-score
#' regressions, and the marker coefficients (with case-bootstrap intervals),
#' the change in R2, and the change in the structural path estimates are
#' reported. A marker that is theoretically unrelated to the substantive
#' constructs but measured by the same method should have near-zero
#' coefficients and leave paths and R2 essentially unchanged if CMB is
#' absent.
#'
#' `marker` is either the name of a construct in the fitted model (its
#' native score is used and it is excluded from the substantive VIF set) or
#' a character vector of indicator columns present in the fitted data but
#' not used by any substantive construct (the marker score is the mean of
#' the standardized indicators, in the orientation supplied).
#'
#' @param fit Converged native fit.
#' @param marker Marker construct name, or marker indicator column names,
#'   or `NULL` (default) for the full-collinearity VIF screen only.
#' @param threshold Full-collinearity VIF threshold (default 3.3).
#' @param R Case-bootstrap replications for the marker coefficients;
#'   `0` reports OLS inference only.
#' @param seed Optional seed; the caller's RNG state is restored.
#' @param level Confidence level for the bootstrap intervals.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @return A `plssem_cmb` object: `$table` (full-collinearity VIF per
#'   substantive construct, unrounded), `$marker_table` (per endogenous
#'   construct: marker coefficient, OLS and bootstrap inference, R2 with
#'   and without the marker, largest absolute path change),
#'   `$path_comparison`, `$marker_correlations`, `$marker_summary`,
#'   `$cautions`, and `$settings`. Marker components are `NULL` when no
#'   marker is supplied.
#' @details Neither diagnostic proves the presence or absence of common
#'   method bias. The full-collinearity VIF threshold is a heuristic screen
#'   that is insensitive when method variance is moderate and can flag
#'   genuinely collinear constructs; the MLMV results are only as good as
#'   the marker choice (theoretically unrelated, same method, adequately
#'   measured) and the fixed-score regressions do not propagate measurement
#'   uncertainty. Harman's single-factor test and the unmeasured latent
#'   method construct (ULMC) approach are deliberately not implemented as
#'   proof: neither can establish that CMB is absent in PLS-SEM. Procedural
#'   remedies (source separation, anonymity, scale design) remain primary.
#' @references
#' Kock, N. (2015). Common method bias in PLS-SEM: A full collinearity
#' assessment approach. International Journal of e-Collaboration, 11(4),
#' 1-10. doi:10.4018/ijec.2015100101
#'
#' Chin, W. W., Thatcher, J. B., Wright, R. T., & Steel, D. (2013).
#' Controlling for common method variance in PLS analysis: The measured
#' latent marker variable approach. In New Perspectives in Partial Least
#' Squares and Related Methods (pp. 231-239). Springer.
#' doi:10.1007/978-1-4614-8283-3_16
#'
#' Richardson, H. A., Simmering, M. J., & Sturman, M. C. (2009). A tale of
#' three perspectives: Examining post hoc statistical techniques for
#' detection and correction of common method variance. Organizational
#' Research Methods, 12(4), 762-800. doi:10.1177/1094428109332834
#' @examples
#' # 1. Agronomic: full-collinearity VIF screen on soil_crop.
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
#'                  pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' cmb <- pls_cmb(fit)
#' cmb$table
#'
#' # 2. Known-truth diagnostic: induced method factor plus a marker.
#' set.seed(7); n <- 400
#' A <- rnorm(n); B <- 0.5 * A + rnorm(n, 0, sqrt(0.75)); meth <- rnorm(n)
#' item <- function(z) 0.7 * z + 0.6 * meth + rnorm(n, 0, 0.5)
#' sim <- data.frame(a1 = item(A), a2 = item(A), a3 = item(A),
#'                   b1 = item(B), b2 = item(B), b3 = item(B),
#'                   mk1 = 0.8 * meth + rnorm(n, 0, 0.6),
#'                   mk2 = 0.8 * meth + rnorm(n, 0, 0.6),
#'                   mk3 = 0.8 * meth + rnorm(n, 0, 0.6))
#' ms <- pls_model(
#'   pls_measurement(pls_reflective("A", paste0("a", 1:3)),
#'                   pls_reflective("B", paste0("b", 1:3)),
#'                   pls_reflective("MARKER", paste0("mk", 1:3))),
#'   pls_structural(pls_path("A", "B")))
#' cmb_sim <- pls_cmb(pls_fit(ms, sim, engine = "native"),
#'                    marker = "MARKER", R = 199L, seed = 1L)
#' cmb_sim$table
#' cmb_sim$marker_table  # marker coefficient away from zero: CMB signal
#'
#' # 3. Integration: structural VIF beside full-collinearity VIF, in Portuguese.
#' pls_structural_assess(fit)$vif
#' cmb_pt <- pls_cmb(fit, lang = "pt")
#' cmb_pt$table
#' cmb_pt$cautions
#' @export
pls_cmb <- function(fit, marker = NULL, threshold = 3.3, R = 999L,
                    seed = NULL, level = 0.95, lang = c("en", "pt")) {
  lang <- match.arg(lang)
  .pls_diag_check_native(fit, "pls_cmb()")
  R <- .pls_diag_validate_R(R, seed, level)
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 1)
    .pls_abort("threshold must be one finite number greater than 1.")
  tx <- function(en, pt) if (lang == "pt") pt else en
  cn <- .pls_construct_names(fit$model)
  cs <- fit$model$measurement$constructs; names(cs) <- cn
  scores <- fit$native$scores
  data_used <- fit$native$data_used
  n <- nrow(scores)
  paths <- .pls_paths_df(fit$model)

  marker_construct <- NA_character_
  marker_indicators <- character()
  marker_score <- NULL
  if (!is.null(marker)) {
    if (!.pls_names_valid(marker) || anyDuplicated(marker))
      .pls_abort("marker must be NULL, one construct name, or distinct marker indicator column names.")
    if (length(marker) == 1L && marker %in% cn) {
      marker_construct <- marker
      marker_indicators <- cs[[marker]]$indicators
      marker_score <- scores[[marker]]
    } else {
      missing_cols <- setdiff(marker, names(data_used))
      if (length(missing_cols))
        .pls_abort("marker indicator column(s) not in the fitted data: ",
                   paste(missing_cols, collapse = ", "),
                   ". Supply a construct name or indicator columns present in the data.")
      manifest <- .pls_manifest_names(fit$model)
      overlap <- intersect(marker, manifest)
      if (length(overlap))
        .pls_abort("marker indicator(s) already used by a substantive construct: ",
                   paste(overlap, collapse = ", "),
                   ". A marker must be measured outside the substantive blocks.")
      Xm <- data_used[, marker, drop = FALSE]
      if (!all(vapply(Xm, is.numeric, logical(1))) ||
          any(!is.finite(as.matrix(Xm))))
        .pls_abort("marker indicators must be numeric and complete in the fitted rows; ",
                   "resolve missing or non-numeric marker values before calling pls_cmb().")
      marker_indicators <- marker
      marker_score <- rowMeans(scale(as.matrix(Xm)))
      if (!is.finite(stats::sd(marker_score)) || stats::sd(marker_score) <= 0)
        .pls_abort("The marker score has zero variance; MLMV is undefined.")
    }
  }
  substantive <- setdiff(cn, marker_construct)
  if (!length(substantive))
    .pls_abort("No substantive constructs remain after excluding the marker construct.")

  vif <- .pls_diagnostic_vif(as.matrix(scores[, substantive, drop = FALSE]))
  table <- data.frame(
    construct = substantive, vif = unname(vif), threshold = threshold,
    within_threshold = ifelse(is.finite(vif), vif <= threshold, NA),
    r2_auxiliary = ifelse(is.finite(vif), 1 - 1 / vif, NA_real_),
    stringsAsFactors = FALSE)
  rownames(table) <- NULL

  marker_table <- NULL; path_comparison <- NULL
  marker_correlations <- NULL; marker_summary <- NULL
  if (!is.null(marker_score)) {
    cors <- vapply(substantive, function(cst)
      stats::cor(marker_score, scores[[cst]]), numeric(1))
    marker_correlations <- data.frame(construct = substantive,
                                      correlation_with_marker = unname(cors),
                                      stringsAsFactors = FALSE)
    marker_summary <- data.frame(
      metric = c("min_abs_correlation", "mean_abs_correlation",
                 "max_abs_correlation"),
      value = c(min(abs(cors)), mean(abs(cors)), max(abs(cors))),
      stringsAsFactors = FALSE)
    endogenous <- intersect(substantive, unique(paths$to))
    mrows <- list(); prows <- list()
    boot_coefs <- list()
    for (cst in endogenous) {
      preds <- setdiff(unique(paths$from[paths$to == cst]), marker_construct)
      y <- scores[[cst]]
      X0 <- as.matrix(scores[, preds, drop = FALSE])
      base <- .pls_cmb_ols(y, X0)
      with_m <- .pls_cmb_ols(y, cbind(X0, marker = marker_score))
      if (is.null(base) || is.null(with_m))
        .pls_abort("Marker regression for construct '", cst,
                   "' is rank-deficient; MLMV is undefined for this model.")
      k <- length(preds)
      coef_m <- unname(with_m$coefficients[k + 2L])
      se_m <- unname(with_m$se[k + 2L])
      t_m <- if (is.finite(se_m) && se_m > 0) coef_m / se_m else NA_real_
      p_ols <- if (is.finite(t_m))
        2 * stats::pt(-abs(t_m), df = with_m$dof) else NA_real_
      path_change <- if (k) {
        est0 <- unname(base$coefficients[seq_len(k) + 1L])
        est1 <- unname(with_m$coefficients[seq_len(k) + 1L])
        data.frame(from = preds, to = cst, estimate_without_marker = est0,
                   estimate_with_marker = est1, change = est1 - est0,
                   stringsAsFactors = FALSE)
      } else NULL
      if (!is.null(path_change)) prows[[cst]] <- path_change
      mrows[[cst]] <- data.frame(
        construct = cst, marker_coefficient = coef_m, ols_se = se_m,
        ols_p_value = p_ols, ci_low = NA_real_, ci_high = NA_real_,
        boot_p_value = NA_real_, n_valid = 0L,
        r2_without_marker = base$r2, r2_with_marker = with_m$r2,
        delta_r2 = with_m$r2 - base$r2,
        max_abs_path_change = if (!is.null(path_change))
          max(abs(path_change$change)) else NA_real_,
        stringsAsFactors = FALSE)
      boot_coefs[[cst]] <- list(preds = preds, draws = rep(NA_real_, R))
    }
    if (R > 0L && length(mrows)) {
      st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
      if (!is.null(seed)) set.seed(seed)
      for (r in seq_len(R)) {
        idx <- sample.int(n, n, replace = TRUE)
        for (cst in names(boot_coefs)) {
          preds <- boot_coefs[[cst]]$preds
          Xb <- cbind(as.matrix(scores[idx, preds, drop = FALSE]),
                      marker = marker_score[idx])
          fb <- .pls_cmb_ols(scores[[cst]][idx], Xb)
          if (!is.null(fb))
            boot_coefs[[cst]]$draws[r] <- unname(fb$coefficients[length(preds) + 2L])
        }
      }
      for (cst in names(mrows)) {
        v <- boot_coefs[[cst]]$draws
        v <- v[is.finite(v)]
        mrows[[cst]]$n_valid <- length(v)
        if (length(v) >= 20L && length(v) >= 0.9 * R) {
          qs <- .pls_quantile(v, c((1 - level) / 2, 1 - (1 - level) / 2))
          mrows[[cst]]$ci_low <- qs[1L]; mrows[[cst]]$ci_high <- qs[2L]
          mrows[[cst]]$boot_p_value <- min(
            1, 2 * (min(sum(v <= 0), sum(v >= 0)) + 1) / (length(v) + 1))
        }
      }
    }
    if (length(mrows)) {
      marker_table <- do.call(rbind, mrows); rownames(marker_table) <- NULL
    } else {
      marker_table <- data.frame(
        construct = character(), marker_coefficient = numeric(),
        ols_se = numeric(), ols_p_value = numeric(), ci_low = numeric(),
        ci_high = numeric(), boot_p_value = numeric(), n_valid = integer(),
        r2_without_marker = numeric(), r2_with_marker = numeric(),
        delta_r2 = numeric(), max_abs_path_change = numeric(),
        stringsAsFactors = FALSE)
    }
    if (length(prows)) {
      path_comparison <- do.call(rbind, prows); rownames(path_comparison) <- NULL
    }
  }

  cautions <- c(
    tx("Neither the full-collinearity VIF nor MLMV proves the presence or absence of common method bias; both are screens whose assumptions must hold.",
       "Nem o VIF de colinearidade total nem o MLMV provam presen\u00e7a ou aus\u00eancia de vi\u00e9s de m\u00e9todo comum; ambos s\u00e3o triagens cujos pressupostos precisam valer."),
    tx("Harman's single-factor test and the unmeasured latent method construct (ULMC) are not implemented as proof: neither can establish that common method bias is absent in PLS-SEM.",
       "O teste de fator \u00fanico de Harman e o construto latente de m\u00e9todo n\u00e3o medido (ULMC) n\u00e3o s\u00e3o implementados como prova: nenhum dos dois estabelece aus\u00eancia de vi\u00e9s de m\u00e9todo comum em PLS-SEM."),
    tx("The 3.3 full-collinearity threshold is a heuristic: it can miss moderate method variance and can flag genuinely collinear substantive constructs.",
       "O limiar 3,3 de colinearidade total \u00e9 uma heur\u00edstica: pode n\u00e3o detectar vari\u00e2ncia de m\u00e9todo moderada e pode sinalizar construtos substantivos genuinamente colineares."))
  if (is.null(marker_score))
    cautions <- c(cautions, tx(
      "No marker supplied: only the full-collinearity screen was run. A measured marker variable (theoretically unrelated, same method) is the stronger diagnostic.",
      "Nenhum marcador fornecido: apenas a triagem de colinearidade total foi executada. Um marcador medido (teoricamente n\u00e3o relacionado, mesmo m\u00e9todo) \u00e9 o diagn\u00f3stico mais forte."))
  else
    cautions <- c(cautions, tx(
      "MLMV validity rests on the marker being theoretically unrelated to the substantive constructs, measured by the same method, and adequately measured; marker regressions use fixed scores and do not propagate measurement uncertainty.",
      "A validade do MLMV repousa no marcador ser teoricamente n\u00e3o relacionado aos construtos substantivos, medido pelo mesmo m\u00e9todo e bem medido; as regress\u00f5es do marcador usam escores fixos e n\u00e3o propagam a incerteza de mensura\u00e7\u00e3o."))
  if (length(substantive) < 3L)
    cautions <- c(cautions, tx(
      "Fewer than three substantive constructs: the full-collinearity VIF is weakly informative.",
      "Menos de tr\u00eas construtos substantivos: o VIF de colinearidade total \u00e9 pouco informativo."))
  if (!is.null(marker_table) && !nrow(marker_table))
    cautions <- c(cautions, tx(
      "No endogenous substantive construct: marker correlations are reported, but there is no structural regression for the MLMV coefficient.",
      "Nenhum construto substantivo end\u00f3geno: as correla\u00e7\u00f5es com o marcador s\u00e3o relatadas, mas n\u00e3o h\u00e1 regress\u00e3o estrutural para o coeficiente MLMV."))
  if (!is.null(marker_table) && nrow(marker_table) && R > 0L &&
      any(marker_table$n_valid < 0.9 * R))
    cautions <- c(cautions, tx(
      "Some marker coefficients had fewer than 90% valid bootstrap replications; their intervals are suppressed.",
      "Alguns coeficientes do marcador tiveram menos de 90% de r\u00e9plicas bootstrap v\u00e1lidas; seus intervalos foram suprimidos."))

  structure(list(
    table = table, marker_table = marker_table,
    path_comparison = path_comparison,
    marker_correlations = marker_correlations,
    marker_summary = marker_summary, cautions = cautions,
    settings = list(marker = marker, marker_construct = marker_construct,
                    marker_indicators = marker_indicators,
                    threshold = threshold, R = R, seed = seed, level = level,
                    lang = lang, engine = fit$engine, n_used = n,
                    substantive_constructs = substantive,
                    basis = "fixed native construct scores")),
    class = "plssem_cmb")
}

#' Print common method bias diagnostics
#'
#' @param x A `plssem_cmb` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "YIELD")))
#' print(pls_cmb(pls_fit(m, d, engine = "native")))
#' @export
print.plssem_cmb <- function(x, ...) {
  cat("<plsSEMflow common method bias diagnostics>\n")
  cat("Constructs:", paste(x$settings$substantive_constructs, collapse = ", "),
      "| threshold =", x$settings$threshold,
      "| marker =", if (is.null(x$settings$marker)) "none"
        else paste(x$settings$marker, collapse = ", "),
      "| n =", x$settings$n_used, "\n")
  print(x$table, row.names = FALSE)
  if (!is.null(x$marker_table) && nrow(x$marker_table)) {
    cat("Marker (MLMV):\n")
    print(x$marker_table, row.names = FALSE)
  }
  invisible(x)
}
