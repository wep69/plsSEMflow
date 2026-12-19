# Assessment ---------------------------------------------------------------

# Diagnostics use the exact complete-case sample and fixed estimated scores.
.pls_alpha <- function(X) {
  X <- as.matrix(X); k <- ncol(X)
  if (k < 2L || any(!is.finite(X))) return(NA_real_)
  v <- apply(X, 2, stats::var)
  tv <- stats::var(rowSums(X))
  if (!is.finite(tv) || tv <= 0) return(NA_real_)
  k/(k-1) * (1 - sum(v)/tv)
}

.pls_rhoc <- function(loadings) {
  if (length(loadings) < 2L || any(!is.finite(loadings)) ||
      any(abs(loadings) > 1 + 1e-10)) return(NA_real_)
  loadings <- pmin(1, pmax(-1, loadings))
  num <- sum(loadings)^2
  den <- num + sum(1 - loadings^2)
  if (den <= 0) return(NA_real_)
  num / den
}

.pls_htmt <- function(data, blocks) {
  cn <- names(blocks); M <- matrix(1, length(cn), length(cn), dimnames = list(cn, cn))
  C <- abs(stats::cor(data[, unique(unlist(blocks)), drop = FALSE]))
  for (i in seq_along(cn)) for (j in seq_along(cn)) if (i < j) {
    xi <- blocks[[i]]; xj <- blocks[[j]]
    hetero <- C[xi, xj, drop = FALSE]
    mono_i <- C[xi, xi, drop = FALSE]; mono_j <- C[xj, xj, drop = FALSE]
    mi <- mono_i[upper.tri(mono_i)]; mj <- mono_j[upper.tri(mono_j)]
    if (!length(mi) || !length(mj) || any(!is.finite(c(mi, mj, hetero)))) {
      M[i,j] <- M[j,i] <- NA_real_; next
    }
    den <- sqrt(mean(mi) * mean(mj))
    M[i,j] <- M[j,i] <- if (den <= .Machine$double.eps) NA_real_ else mean(hetero) / den
  }
  M
}

# Individual auxiliary regressions avoid inversion of a singular correlation
# matrix and distinguish exact collinearity (Inf) from undefined variance (NA).
.pls_diagnostic_vif <- function(X) {
  X <- as.matrix(X); k <- ncol(X)
  if (!k) return(numeric())
  vapply(seq_len(k), function(j) {
    y <- X[, j]; tss <- sum((y - mean(y))^2)
    if (any(!is.finite(y)) || !is.finite(tss) || tss <= 0) return(NA_real_)
    if (k == 1L) return(1)
    z <- X[, -j, drop = FALSE]
    if (any(!is.finite(z))) return(NA_real_)
    zsd <- apply(z, 2, stats::sd)
    if (any(!is.finite(zsd) | zsd <= 0)) return(NA_real_)
    fit <- stats::lm.fit(cbind(1, scale(z)), (y - mean(y))/sqrt(tss))
    ratio <- sum(fit$residuals^2)
    if (ratio <= .Machine$double.eps) Inf else 1 / ratio
  }, numeric(1))
}

.pls_fixed_score_r2 <- function(y, X) {
  tss <- sum((y - mean(y))^2)
  if (!is.finite(tss) || tss <= 0) return(NA_real_)
  if (!ncol(X)) return(0)
  fit <- stats::lm.fit(cbind(1, X), y)
  if (fit$rank < ncol(X) + 1L || length(y) <= fit$rank) return(NA_real_)
  1 - sum(fit$residuals^2) / tss
}

#' Assess the measurement model
#'
#' Computes measurement-model diagnostics (loadings, reliability, AVE,
#' HTMT/HTMT2, Fornell-Larcker, cross-loadings, and formative VIF) for a
#' fitted model.
#'
#' @param fit Fitted model.
#' @return List with loadings, reliability, AVE, HTMT, HTMT2, score-based Fornell-Larcker, cross-loadings, formative VIF and diagnostic metadata where applicable.
#' @details Native reliability and AVE are descriptive score-based diagnostics.
#'   Single-indicator reliability and AVE, and undefined off-diagonal HTMT, are NA.
#'   HTMT2 requires strictly positive correlations for each pair; Fornell-Larcker
#'   uses native score correlations, not corrected common-factor correlations.
#'   Infinite VIF indicates numerical collinearity; NA indicates undefined variance.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'   ),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#' )
#' fit <- pls_fit(m, d, engine = "native")
#' ma <- pls_measurement_assess(fit)
#' ma$reliability
#' ma$htmt
#' @export
pls_measurement_assess <- function(fit) {
  .pls_check_fit(fit)
  if (fit$engine == "cSEM") return(cSEM::assess(fit$backend))
  if (fit$engine != "native") .pls_abort("Unified measurement assessment is currently guaranteed for native and cSEM engines.")
  d <- fit$native$data_used
  constructs <- fit$model$measurement$constructs
  rel <- list(); vifs <- list(); blocks <- list()
  for (cst in constructs) {
    inds <- cst$indicators; blocks[[cst$name]] <- inds
    ld <- fit$native$loadings$loading[fit$native$loadings$construct == cst$name]
    if (cst$type == "reflective") {
      rel[[cst$name]] <- data.frame(construct = cst$name, alpha = .pls_alpha(d[, inds, drop = FALSE]),
                                    rhoC = .pls_rhoc(ld), AVE = if (length(ld) >= 2L && all(is.finite(ld))) mean(ld^2) else NA_real_, stringsAsFactors = FALSE)
    } else {
      if (length(inds) > 1) {
        vif <- .pls_diagnostic_vif(d[, inds, drop = FALSE])
        vifs[[cst$name]] <- data.frame(construct = cst$name, indicator = inds, VIF = vif, stringsAsFactors = FALSE)
      }
    }
  }
  reflective_blocks <- blocks[vapply(constructs, function(x) x$type == "reflective", logical(1))]
  htmt <- if (length(reflective_blocks) >= 2) .pls_htmt(d, reflective_blocks) else NULL
  htmt2 <- if (length(reflective_blocks) >= 2) .pls_htmt2(d, reflective_blocks) else NULL
  reliability <- if(length(rel)) do.call(rbind, rel) else data.frame(construct=character(), alpha=numeric(), rhoC=numeric(), AVE=numeric())
  fl <- .pls_fornell_score(fit$native$scores, reliability)
  cross <- .pls_cross_loadings(d, fit$native$scores, constructs)
  list(loadings = fit$native$loadings, weights = fit$native$weights,
       reliability = reliability,
       htmt = htmt, htmt2 = htmt2, fornell_larcker = fl, cross_loadings = cross, formative_vif = if(length(vifs)) do.call(rbind, vifs) else data.frame(construct=character(), indicator=character(), VIF=numeric()),
       diagnostics = list(n_used=nrow(d), converged=fit$native$converged,
                          reliability_basis="raw-score alpha; signed native PLS score loadings for rhoC and AVE; not common-factor PLSc",
                          htmt_basis="absolute correlations; off-diagonal NA when undefined",
                          htmt2_basis="strict positive indicator correlations; no automatic recoding",
                          fornell_larcker_basis="native score correlations and score-based AVE; descriptive proxy"))
}

#' Assess the structural model
#'
#' Computes structural-model diagnostics (path estimates, R2 and adjusted
#' R2, fixed-score f2 effect sizes, and construct-score VIF) for a fitted
#' model.
#'
#' @param fit Fitted model.
#' @return List with paths, R2, adjusted R2, fixed-score f2 effect sizes, construct-score VIF and diagnostic metadata.
#' @details Native f2 uses reduced regressions on fixed estimated scores, not
#'   re-estimated PLS models. It is NA when the full residual variance is
#'   numerically zero. Exogenous constructs have NA R2 and adjusted R2.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'   ),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#' )
#' fit <- pls_fit(m, d, engine = "native")
#' sa <- pls_structural_assess(fit)
#' sa$paths
#' sa$r2
#' @export
pls_structural_assess <- function(fit) {
  .pls_check_fit(fit)
  if (fit$engine == "cSEM") return(cSEM::assess(fit$backend))
  if (fit$engine != "native") .pls_abort("Unified structural assessment is currently guaranteed for native and cSEM engines.")
  scores <- as.data.frame(fit$native$scores); paths <- fit$native$paths
  f2rows <- list(); vifrows <- list()
  r2adj <- stats::setNames(rep(NA_real_, length(fit$native$r2)), names(fit$native$r2))
  for (to in unique(paths$to)) {
    from <- unique(paths$from[paths$to == to])
    y <- scores[[to]]
    X <- as.matrix(scores[, from, drop = FALSE])
    r2f <- .pls_fixed_score_r2(y, X)
    n <- length(y); p <- length(from)
    if (is.finite(r2f) && n > p + 1L) r2adj[to] <- 1 - (1-r2f)*(n-1)/(n-p-1)
    v <- .pls_diagnostic_vif(X)
    vifrows[[to]] <- data.frame(from = from, to = to, VIF = v, stringsAsFactors = FALSE)
    for (x in from) {
      redfrom <- setdiff(from, x)
      r2r <- .pls_fixed_score_r2(y, as.matrix(scores[, redfrom, drop = FALSE]))
      f2 <- if (!is.finite(r2f) || !is.finite(r2r) || 1-r2f <= .Machine$double.eps) NA_real_ else max(0, r2f-r2r)/(1-r2f)
      f2rows[[length(f2rows)+1L]] <- data.frame(from=x,to=to,f2=f2, stringsAsFactors = FALSE)
    }
  }
  list(paths = paths, r2 = data.frame(construct = names(fit$native$r2), R2 = as.numeric(fit$native$r2), R2_adjusted=as.numeric(r2adj)),
       f2 = if(length(f2rows)) do.call(rbind,f2rows) else data.frame(from=character(),to=character(),f2=numeric()),
       vif = if(length(vifrows)) do.call(rbind,vifrows) else data.frame(from=character(),to=character(),VIF=numeric()),
       diagnostics=list(n_used=nrow(scores), converged=fit$native$converged,
                        f2_basis="fixed estimated scores; reduced regressions, not re-estimated PLS models",
                        f2_undefined="NA when full R2 is numerically one or regression is undefined"))
}

#' Assess measurement and structural results
#'
#' Runs [pls_measurement_assess()] and [pls_structural_assess()] and returns
#' both results in a single list.
#'
#' @param fit Fitted model.
#' @return Combined assessment list.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))
#'   ),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD"))
#' )
#' fit <- pls_fit(m, d, engine = "native")
#' a <- pls_assess(fit)
#' names(a)
#' a$structural$r2
#' @export
pls_assess <- function(fit) {
  list(measurement = pls_measurement_assess(fit), structural = pls_structural_assess(fit))
}
