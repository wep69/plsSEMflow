# Missing-data audit and treatment (pls_missing) ------------------------------
# Native implementation from the published definitions: EM for a multivariate
# normal mean/covariance under MAR (Dempster, Laird and Rubin, 1977; Little
# and Rubin, 2020), Little's (1988) MCAR test, EM-weighting as PLS-PM on the
# correlation matrix of the EM expected sufficient statistics, and
# MI-bootstrap / bootstrap-MI pooling of bootstrap draws (Liu, Chin, Cheah,
# Hair and Lyu, 2025, for the method comparison; Venturini et al., PsyArXiv
# preprint, not peer reviewed, for the MI-Boot/Boot-MI pooling discussion).
# Multiple imputation itself is delegated to the optional 'mice' package
# (Suggests, requireNamespace); no GPL code is copied into this MIT package.

.pls_missing_tx <- function(lang, en, pt) if (identical(lang, "pt")) pt else en

# EM for mu/Sigma of a multivariate normal with arbitrary missing patterns.
# ML divisor n. Returns conditional-mean completed matrix as well.
.pls_em_normal <- function(X, tol = 1e-7, max_iter = 500L, start = NULL) {
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  miss <- is.na(X)
  if (any(colSums(!miss) < 2L))
    .pls_abort("EM needs at least two observed values in every indicator.")
  patterns <- split(seq_len(n), drop(miss %*% 2^(seq_len(p) - 1L)))
  pat <- lapply(patterns, function(rows) {
    o <- which(!miss[rows[1L], ])
    list(rows = rows, obs = o, mis = setdiff(seq_len(p), o))
  })
  ridge <- FALSE
  pd_floor <- function(S) {
    S <- (S + t(S)) / 2
    if (!is.null(tryCatch(chol(S), error = function(e) NULL))) return(S)
    ev <- eigen(S, symmetric = TRUE)
    floor <- max(1e-10 * mean(diag(S)), .Machine$double.eps)
    ridge <<- TRUE
    ev$values <- pmax(ev$values, floor)
    S <- ev$vectors %*% (ev$values * t(ev$vectors))
    (S + t(S)) / 2
  }
  if (!is.null(start)) {
    mu <- start$mu; Sigma <- pd_floor(start$Sigma)
  } else {
    mu <- colMeans(X, na.rm = TRUE)
    Sigma <- stats::cov(X, use = "pairwise.complete.obs")
    Sigma[!is.finite(Sigma)] <- 0
    diag(Sigma) <- ifelse(is.finite(diag(Sigma)) & diag(Sigma) > 0,
                           diag(Sigma), 1)
    Sigma <- pd_floor(Sigma)
  }
  converged <- FALSE; delta <- Inf; iter <- 0L
  while (iter < max_iter && delta > tol) {
    iter <- iter + 1L
    # E-step via the precision matrix (one inverse per iteration):
    # E[x_m | x_o] = mu_m - P_mm^-1 P_mo (x_o - mu_o), Cov = P_mm^-1.
    P <- chol2inv(chol(Sigma))
    S1 <- numeric(p); S2 <- matrix(0, p, p)
    for (ptn in pat) {
      rows <- ptn$rows; o <- ptn$obs; m <- ptn$mis
      E <- matrix(mu, length(rows), p, byrow = TRUE)
      C <- matrix(0, p, p)
      if (length(o)) {
        Xo <- X[rows, o, drop = FALSE]
        E[, o] <- Xo
        if (length(m)) {
          Cmm <- chol2inv(chol(P[m, m, drop = FALSE]))
          B <- -Cmm %*% P[m, o, drop = FALSE]
          E[, m] <- rep(mu[m], each = length(rows)) +
            (Xo - rep(mu[o], each = length(rows))) %*% t(B)
          C[m, m] <- Cmm
        }
      } else {
        C <- Sigma
      }
      S1 <- S1 + colSums(E)
      S2 <- S2 + crossprod(E) + length(rows) * C
    }
    mu_new <- S1 / n
    Sigma_new <- pd_floor(S2 / n - tcrossprod(mu_new))
    delta <- max(abs(mu_new - mu) / (1 + abs(mu)),
                 abs(Sigma_new - Sigma) / (1 + abs(Sigma)))
    mu <- mu_new; Sigma <- Sigma_new
    converged <- is.finite(delta) && delta <= tol
  }
  # Observed-data log-likelihood and conditional-mean completion at the
  # final parameters.
  loglik <- 0
  completed <- X
  for (ptn in pat) {
    rows <- ptn$rows; o <- ptn$obs; m <- ptn$mis
    if (length(o)) {
      Xo <- X[rows, o, drop = FALSE]
      So <- Sigma[o, o, drop = FALSE]
      ch <- tryCatch(chol(So), error = function(e) NULL)
      if (!is.null(ch)) {
        z <- forwardsolve(t(ch), t(sweep(Xo, 2L, mu[o], "-")))
        loglik <- loglik - 0.5 * (length(rows) *
          (length(o) * log(2 * pi) + 2 * sum(log(diag(ch)))) +
          sum(z^2))
      } else {
        loglik <- NA_real_
      }
      if (length(m)) {
        B <- Sigma[m, o, drop = FALSE] %*% .pls_safe_solve(So)
        completed[rows, m] <- rep(mu[m], each = length(rows)) +
          (Xo - rep(mu[o], each = length(rows))) %*% t(B)
      }
    } else {
      completed[rows, ] <- matrix(mu, length(rows), p, byrow = TRUE)
    }
  }
  names(mu) <- colnames(X)
  dimnames(Sigma) <- list(colnames(X), colnames(X))
  list(mu = mu, Sigma = Sigma, completed = completed, iterations = iter,
       converged = converged, final_change = delta, loglik = loglik,
       n_patterns = length(pat), ridge_applied = ridge, patterns = pat)
}

# Little's (1988) MCAR test using EM estimates.
.pls_little_test <- function(X, em) {
  X <- as.matrix(X); p <- ncol(X)
  stat <- 0; df <- -p; used <- 0L
  for (ptn in em$patterns) {
    o <- ptn$obs
    if (!length(o)) next
    d <- colMeans(X[ptn$rows, o, drop = FALSE]) - em$mu[o]
    stat <- stat + length(ptn$rows) *
      drop(t(d) %*% .pls_safe_solve(em$Sigma[o, o, drop = FALSE], d))
    df <- df + length(o); used <- used + 1L
  }
  if (df <= 0L || !is.finite(stat))
    return(list(statistic = NA_real_, df = as.integer(max(df, 0L)),
                p_value = NA_real_, n_patterns = used,
                status = "not_testable"))
  list(statistic = stat, df = as.integer(df),
       p_value = stats::pchisq(stat, df, lower.tail = FALSE),
       n_patterns = used, status = "tested")
}

# PLS-PM (path weighting) computed from an indicator correlation matrix.
# Mirrors the native engine's conventions (unit-length outer weights,
# standardized scores, dominant-loading sign) so that, without missing data,
# it reproduces the native fit on the same data.
.pls_pls_cor <- function(Rmat, model, max_iter = 300L, tol = 1e-7) {
  constructs <- model$measurement$constructs
  cn <- vapply(constructs, `[[`, character(1), "name")
  blocks <- lapply(constructs, function(cst) match(cst$indicators, rownames(Rmat)))
  names(blocks) <- cn
  J <- length(cn)
  W <- lapply(blocks, function(b) rep(1 / sqrt(length(b)), length(b)))
  paths <- .pls_paths_df(model)
  A <- matrix(0, J, J, dimnames = list(cn, cn))
  if (nrow(paths)) for (i in seq_len(nrow(paths)))
    A[paths$from[i], paths$to[i]] <- 1
  score_var <- function(W) vapply(seq_len(J), function(j)
    drop(t(W[[j]]) %*% Rmat[blocks[[j]], blocks[[j]], drop = FALSE] %*% W[[j]]),
    numeric(1))
  cor_xy <- function(W, sv) {
    out <- matrix(0, nrow(Rmat), J, dimnames = list(rownames(Rmat), cn))
    for (k in seq_len(J))
      out[, k] <- drop(Rmat[, blocks[[k]], drop = FALSE] %*% W[[k]]) /
        sqrt(sv[k])
    out
  }
  phi_of <- function(W, sv) {
    Phi <- matrix(0, J, J, dimnames = list(cn, cn))
    for (a in seq_len(J)) for (b in seq_len(J))
      Phi[a, b] <- drop(t(W[[a]]) %*%
        Rmat[blocks[[a]], blocks[[b]], drop = FALSE] %*% W[[b]]) /
        sqrt(sv[a] * sv[b])
    Phi
  }
  iter <- 0L; delta <- Inf
  while (iter < max_iter && delta > tol) {
    iter <- iter + 1L
    sv <- score_var(W)
    if (any(!is.finite(sv) | sv <= .Machine$double.eps))
      .pls_abort("Undefined construct score variance in correlation-matrix PLS.")
    Cxy <- cor_xy(W, sv); Phi <- phi_of(W, sv)
    Wnew <- W
    for (j in seq_len(J)) {
      pred <- which(A[, j] != 0); succ <- which(A[j, ] != 0)
      e <- numeric(J)
      if (length(pred))
        e[pred] <- drop(.pls_safe_solve(Phi[pred, pred, drop = FALSE],
                                        Phi[pred, j]))
      if (length(succ)) e[succ] <- Phi[j, succ]
      if (!length(pred) && !length(succ)) e[j] <- 1
      var_z <- drop(t(e) %*% Phi %*% e)
      if (!is.finite(var_z) || var_z <= .Machine$double.eps) {
        e <- numeric(J); e[j] <- 1; var_z <- 1
      }
      r <- drop(Cxy[blocks[[j]], , drop = FALSE] %*% e) / sqrt(var_z)
      w <- if (identical(constructs[[j]]$mode, "A")) r else
        drop(.pls_safe_solve(Rmat[blocks[[j]], blocks[[j]], drop = FALSE], r))
      if (any(!is.finite(w)) || sqrt(sum(w^2)) <= .Machine$double.eps)
        .pls_abort("Undefined or zero outer weights for construct: ", cn[j])
      Wnew[[j]] <- w / sqrt(sum(w^2))
    }
    delta <- max(vapply(seq_len(J), function(j)
      max(abs(W[[j]] - Wnew[[j]])), numeric(1)))
    W <- Wnew
  }
  sv <- score_var(W); Cxy <- cor_xy(W, sv); Phi <- phi_of(W, sv)
  for (j in seq_len(J)) {
    ld <- Cxy[blocks[[j]], j]
    if (length(ld) && ld[which.max(abs(ld))] < 0) {
      W[[j]] <- -W[[j]]; Cxy[, j] <- -Cxy[, j]
      Phi[j, ] <- -Phi[j, ]; Phi[, j] <- -Phi[, j]; Phi[j, j] <- 1
    }
  }
  path_rows <- list(); r2 <- stats::setNames(rep(NA_real_, J), cn)
  for (to in unique(paths$to)) {
    from <- unique(paths$from[paths$to == to])
    beta <- drop(.pls_safe_solve(Phi[from, from, drop = FALSE], Phi[from, to]))
    r2[to] <- drop(t(beta) %*% Phi[from, to])
    path_rows[[to]] <- data.frame(from = from, to = to,
                                  estimate = as.numeric(beta),
                                  stringsAsFactors = FALSE)
  }
  path_df <- if (length(path_rows)) do.call(rbind, path_rows) else
    data.frame(from = character(), to = character(), estimate = numeric(),
               stringsAsFactors = FALSE)
  rownames(path_df) <- NULL
  load_rows <- list(); weight_rows <- list()
  for (j in seq_len(J)) {
    inds <- constructs[[j]]$indicators
    load_rows[[j]] <- data.frame(construct = cn[j], indicator = inds,
                                 loading = Cxy[blocks[[j]], j],
                                 stringsAsFactors = FALSE)
    weight_rows[[j]] <- data.frame(construct = cn[j], indicator = inds,
                                   weight = W[[j]], stringsAsFactors = FALSE)
  }
  list(paths = path_df, loadings = do.call(rbind, load_rows),
       weights = do.call(rbind, weight_rows), r2 = r2,
       iterations = iter, converged = is.finite(delta) && delta <= tol,
       final_change = delta, score_cor = Phi)
}

# Parameter vector (paths + loadings) with metadata, from a native fit result
# or a correlation-matrix PLS result (same $paths/$loadings shape).
.pls_missing_params <- function(res) {
  meta <- list(); vals <- numeric()
  if (nrow(res$paths)) {
    meta$path <- data.frame(
      parameter = paste0("path::", res$paths$from, "->", res$paths$to),
      component = "path", label = paste(res$paths$from, "->", res$paths$to),
      from = res$paths$from, to = res$paths$to,
      construct = NA_character_, indicator = NA_character_,
      stringsAsFactors = FALSE)
    vals <- c(vals, stats::setNames(res$paths$estimate, meta$path$parameter))
  }
  meta$loading <- data.frame(
    parameter = paste0("loading::", res$loadings$construct, "::",
                       res$loadings$indicator),
    component = "loading",
    label = paste0(res$loadings$construct, ":", res$loadings$indicator),
    from = NA_character_, to = NA_character_,
    construct = res$loadings$construct, indicator = res$loadings$indicator,
    stringsAsFactors = FALSE)
  vals <- c(vals, stats::setNames(res$loadings$loading,
                                  meta$loading$parameter))
  list(values = vals, meta = do.call(rbind, meta))
}

# Flip construct signs so loadings align (cosine) with the reference.
.pls_missing_align <- function(values, meta, reference) {
  ld <- meta$component == "loading"
  signs <- stats::setNames(rep(1, length(unique(meta$construct[ld]))),
                           unique(meta$construct[ld]))
  for (cst in names(signs)) {
    idx <- which(ld & meta$construct == cst)
    cos <- sum(values[idx] * reference[idx])
    if (is.finite(cos) && cos < 0) signs[cst] <- -1
  }
  out <- values
  for (i in seq_len(nrow(meta))) {
    if (meta$component[i] == "loading")
      out[i] <- values[i] * signs[[meta$construct[i]]]
    else
      out[i] <- values[i] * signs[[meta$from[i]]] * signs[[meta$to[i]]]
  }
  out
}

# One point fit under a non-MI method on indicator matrix X (rows = cases).
.pls_missing_fit_once <- function(method, model, X, em_tol, em_max_iter,
                                  em_start = NULL) {
  vars <- colnames(X)
  df <- as.data.frame(X, check.names = FALSE)
  if (method == "listwise") {
    keep <- stats::complete.cases(X)
    if (sum(keep) < 10L)
      .pls_abort("Listwise deletion retains only ", sum(keep),
                 " complete cases; at least 10 are required here. ",
                 "Use an imputation/EM method or collect more data.")
    res <- .pls_native_fit(model, df[keep, , drop = FALSE],
                           na_action = "fail")
    return(list(res = res, n_used = sum(keep), em = NULL))
  }
  if (method == "mean") {
    mu <- colMeans(X, na.rm = TRUE)
    for (j in seq_along(vars)) df[[j]][is.na(df[[j]])] <- mu[j]
    res <- .pls_native_fit(model, df, na_action = "fail")
    return(list(res = res, n_used = nrow(X), em = NULL))
  }
  em <- .pls_em_normal(X, tol = em_tol, max_iter = em_max_iter,
                       start = em_start)
  if (method == "em") {
    cdf <- as.data.frame(em$completed, check.names = FALSE)
    res <- .pls_native_fit(model, cdf, na_action = "fail")
    return(list(res = res, n_used = nrow(X), em = em))
  }
  # em_weight: PLS on the correlation matrix of the EM covariance.
  d <- sqrt(diag(em$Sigma))
  Rmat <- em$Sigma / tcrossprod(d)
  diag(Rmat) <- 1
  res <- .pls_pls_cor(Rmat, model)
  list(res = res, n_used = nrow(X), em = em)
}

# mice adapter: returns a list of completed indicator data frames.
.pls_mice_impute <- function(X, m, maxit, mice_method, dots) {
  .pls_require("mice", "for multiple imputation in pls_missing().")
  df <- as.data.frame(X, check.names = FALSE)
  if (!anyNA(X))
    return(list(datasets = replicate(m, df, simplify = FALSE),
                warnings = character(), no_missing = TRUE))
  args <- c(list(data = df, m = m, maxit = maxit, method = mice_method,
                 printFlag = FALSE), dots)
  if (anyDuplicated(names(args)))
    .pls_abort("Duplicated mice arguments; pass each mice option once via ....")
  warns <- character()
  imp <- withCallingHandlers(
    do.call(mice::mice, args),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  datasets <- mice::complete(imp, action = "all")
  if (is.data.frame(datasets)) datasets <- list(datasets)
  datasets <- lapply(datasets, function(z) {
    z <- as.data.frame(z, check.names = FALSE)[, colnames(X), drop = FALSE]
    if (anyNA(z)) .pls_abort("mice returned incomplete data; inspect the ",
                             "imputation model (method/maxit).")
    z
  })
  list(datasets = datasets, warnings = unique(warns), no_missing = FALSE)
}

.pls_missing_table <- function(meta, estimate, draws, level) {
  alpha <- 1 - level
  tab <- data.frame(parameter = meta$parameter, component = meta$component,
                    label = meta$label, estimate = unname(estimate),
                    boot_mean = NA_real_, se = NA_real_,
                    ci_low = NA_real_, ci_high = NA_real_,
                    n_valid = 0L, valid_fraction = NA_real_,
                    status = "no_bootstrap", stringsAsFactors = FALSE)
  if (!is.null(draws) && nrow(draws)) {
    for (j in seq_len(ncol(draws))) {
      v <- draws[is.finite(draws[, j]), j]
      tab$n_valid[j] <- length(v)
      tab$valid_fraction[j] <- length(v) / nrow(draws)
      if (length(v)) tab$boot_mean[j] <- mean(v)
      if (length(v) >= 2L) tab$se[j] <- stats::sd(v)
      if (length(v) >= 20L && tab$valid_fraction[j] >= 0.90) {
        qs <- .pls_quantile(v, c(alpha / 2, 1 - alpha / 2))
        tab$ci_low[j] <- qs[1L]; tab$ci_high[j] <- qs[2L]
        tab$status[j] <- "ok"
      } else {
        tab$status[j] <- "insufficient_draws"
      }
    }
  }
  tab
}

#' Audit and treat missing indicator data in a PLS-SEM model
#'
#' `pls_missing()` first audits missingness in the model's indicators
#' (percentages per variable and case, missingness patterns, Little's MCAR
#' test and missingness--observed associations as *diagnostics*, never as
#' proof of a mechanism) and then, unless `method = "audit"`, estimates the
#' native PLS-PM model under a declared missing-data treatment with
#' bootstrap percentile intervals for paths and loadings.
#'
#' @details
#' Methods:
#' * `"audit"`: audit only (reuses [pls_preprocess_audit()] and extends it).
#' * `"listwise"` and `"mean"`: complete-case deletion and mean replacement,
#'   included as labelled reference methods. Deletion is generally
#'   unreliable beyond about 10% missingness and mean replacement distorts
#'   variances and covariances (Liu et al., 2025); neither is a default.
#' * `"em"`: native EM algorithm for the mean and covariance of a
#'   multivariate normal distribution under MAR (Dempster et al., 1977),
#'   followed by single imputation of conditional means and a native fit on
#'   the completed data. Conditional-mean imputation shrinks the variance of
#'   imputed cells, so `"em"` standard errors tend to be optimistic.
#' * `"em_weight"`: the same EM estimates, but PLS-PM (path weighting) is
#'   computed on the correlation matrix of the EM covariance, i.e. on the
#'   expected sufficient statistics: every incomplete case contributes its
#'   conditional expectations `E[x]` and `E[xx']` (fractional information
#'   weight) instead of one filled-in value. This is the definition used
#'   here; identity with proprietary "EM weighting" implementations is not
#'   claimed. Construct scores are not available under this method.
#' * `"mi_boot"` and `"boot_mi"`: multiple imputation by chained equations
#'   through the optional `mice` package (Suggests; FCS, predictive mean
#'   matching by default), combined with the bootstrap. The point estimate
#'   is the mean over the `m` imputations of the original data. Intervals
#'   are percentiles of the pooled bootstrap draws: `"mi_boot"` bootstraps
#'   within each imputed dataset (`R/m` draws each), `"boot_mi"` bootstraps
#'   the incomplete data and imputes each resample once. Rubin's pooling
#'   rules are *not* used: they assume a within-imputation variance that is
#'   not compatible with bootstrap PLS inference (Venturini et al., PsyArXiv
#'   preprint, not peer reviewed). Between- and within-imputation variances
#'   are reported as descriptive diagnostics only. There is deliberately no
#'   imputation-only method, because without the bootstrap layer it would
#'   have no valid standard error under this pooling rule.
#'
#' For `"listwise"`, `"mean"`, `"em"` and `"em_weight"`, intervals come from
#' a case (or cluster) bootstrap that reapplies the whole treatment in every
#' replicate. Draws are sign-aligned to the point estimate by loading
#' cosine. Percentile intervals require at least 20 valid draws and 90%
#' valid replicates, otherwise they are suppressed and flagged, never
#' silently replaced.
#'
#' The mechanism diagnostics cannot identify MAR versus MNAR: rejecting
#' Little's test rules out MCAR (under its normality assumptions) but is
#' equally consistent with MAR and MNAR, and not rejecting it does not prove
#' MCAR. No method here is consistent under MNAR without an explicit
#' selection/pattern-mixture model; results under suspected MNAR are
#' sensitivity analyses at best. Only the model's indicators enter the
#' imputation/EM model; auxiliary variables and clustering of the
#' missingness process are not modelled (`cluster` only changes bootstrap
#' resampling). EM bootstrap replicates refit the EM algorithm, so at high
#' missingness with many patterns `method = "em"`/`"em_weight"` with large
#' `R` can take minutes; a smaller `R` or larger `em_tol` is the declared
#' trade-off. The native engine supports linear first-order models, so
#' advanced specifications are refused.
#'
#' @param model A model created by [pls_model()].
#' @param data Data frame containing the model's indicators (extra columns
#'   are ignored except `cluster`).
#' @param method Missing-data method; see Details.
#' @param m Number of imputations for `"mi_boot"`/`"boot_mi"`.
#' @param R Bootstrap replicates (total pooled draws for `"mi_boot"`);
#'   `0` gives point estimates only.
#' @param seed Optional reproducibility seed; the caller's RNG state is
#'   restored.
#' @param level Confidence level for percentile intervals.
#' @param cluster Optional column name declaring independent units for
#'   bootstrap resampling.
#' @param maxit mice iterations per imputation.
#' @param mice_method mice imputation method (default `"pmm"`).
#' @param em_tol EM convergence tolerance (scaled maximum change in
#'   mean/covariance).
#' @param em_max_iter Maximum EM iterations.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @param ... Additional arguments passed to `mice::mice()` for the MI
#'   methods (declared adapter arguments only).
#' @return An object of class `plssem_missing`: `$table` (audit table for
#'   `method = "audit"`, otherwise path/loading estimates with bootstrap
#'   intervals), `$audit` (the [pls_preprocess_audit()] object), `$patterns`,
#'   `$cases`, `$mechanism` (Little test and association diagnostics),
#'   `$em` (EM diagnostics when applicable), `$imputations` and
#'   `$bootstrap` (replicate diagnostics: `m`, `R`, failures),
#'   `$draws`, `$cautions`, and `$settings`.
#' @references
#' Dempster, A. P., Laird, N. M., & Rubin, D. B. (1977). Maximum likelihood
#' from incomplete data via the EM algorithm. *JRSS B*, 39, 1--38.
#'
#' Little, R. J. A. (1988). A test of missing completely at random for
#' multivariate data with missing values. *JASA*, 83, 1198--1202.
#'
#' Liu, Y., Chin, W. W., Cheah, J.-H., Hair, J. F., & Lyu, C. (2025).
#' Missing data in PLS-SEM. *Journal of Business Research*, 201, 115739.
#'
#' Venturini, S., et al. (2026). MI-bootstrap pooling in PLS-SEM. PsyArXiv
#' preprint (not peer reviewed).
#' @examples
#' # 1. Agronomic: soil/lab and yield indicators missing across plots.
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
#'                  pls_path("NUTR", "YIELD")))
#' dm <- d
#' dm$leaf_n[seq(3, nrow(dm), by = 7)] <- NA   # lab samples lost
#' dm$grain_yield[seq(5, nrow(dm), by = 11)] <- NA
#' audit <- pls_missing(m, dm, method = "audit")
#' audit$table
#' audit$mechanism$verdict
#' # Small R for illustration; use many more replicates in practice.
#' emw <- pls_missing(m, dm, method = "em_weight", R = 49L, seed = 1L)
#' emw$table[emw$table$component == "path", ]
#'
#' # 2. Known truth: MAR missingness driven by the observed antecedent.
#' set.seed(42); n <- 300
#' A <- rnorm(n); B <- 0.5 * A + sqrt(0.75) * rnorm(n)
#' C <- 0.4 * B + 0.2 * A + sqrt(0.72) * rnorm(n)
#' mk <- function(z) 0.8 * z + 0.6 * rnorm(n)
#' sim <- data.frame(a1 = mk(A), a2 = mk(A), a3 = mk(A),
#'                   b1 = mk(B), b2 = mk(B), b3 = mk(B),
#'                   c1 = mk(C), c2 = mk(C), c3 = mk(C))
#' ms <- pls_model(
#'   pls_measurement(pls_reflective("A", c("a1", "a2", "a3")),
#'                   pls_reflective("B", c("b1", "b2", "b3")),
#'                   pls_reflective("C", c("c1", "c2", "c3"))),
#'   pls_structural(pls_path("A", "B"), pls_path("B", "C"),
#'                  pls_path("A", "C")))
#' p_miss <- plogis(-1.6 + 1.2 * A)  # MAR: depends on observed A only
#' sim$b1[runif(n) < p_miss] <- NA
#' sim$c1[runif(n) < p_miss] <- NA
#' lw <- pls_missing(ms, sim, method = "listwise", R = 0L)
#' ew <- pls_missing(ms, sim, method = "em_weight", R = 0L)
#' rbind(listwise = lw$table$estimate[lw$table$component == "path"],
#'       em_weight = ew$table$estimate[ew$table$component == "path"])
#'
#' # 3. Integration + Portuguese cautions (MI via mice when available).
#' if (requireNamespace("mice", quietly = TRUE)) {
#'   mib <- pls_missing(m, dm, method = "mi_boot", m = 3L, R = 30L,
#'                      maxit = 3L, seed = 1L, lang = "pt")
#'   mib$table[mib$table$component == "path", ]
#'   mib$cautions
#' }
#' @export
pls_missing <- function(model, data,
                        method = c("audit", "listwise", "mean", "em",
                                   "em_weight", "mi_boot", "boot_mi"),
                        m = 20L, R = 999L, seed = NULL, level = 0.95,
                        cluster = NULL, maxit = 5L, mice_method = "pmm",
                        em_tol = 1e-7, em_max_iter = 500L,
                        lang = c("en", "pt"), ...) {
  method <- match.arg(method); lang <- match.arg(lang)
  tx <- function(en, pt) .pls_missing_tx(lang, en, pt)
  .pls_validate_model(model, data)
  if (.pls_is_advanced(model))
    .pls_abort("pls_missing() uses the native engine, which supports linear ",
               "first-order models only; advanced specifications are refused.")
  vars <- .pls_manifest_names(model)
  if (!is.null(cluster) &&
      (!is.character(cluster) || length(cluster) != 1L || is.na(cluster) ||
       !cluster %in% names(data) || anyNA(data[[cluster]])))
    .pls_abort("cluster must name one complete column of data. Available: ",
               paste(names(data), collapse = ", "), ".")
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 2 ||
      m != floor(m))
    .pls_abort("m must be an integer of at least 2 (imputations).")
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 0 ||
      R != floor(R) || R > .Machine$integer.max)
    .pls_abort("R must be a non-negative integer (0 = point estimates only).")
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
                         !is.finite(seed)))
    .pls_abort("seed must be NULL or one finite number.")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    .pls_abort("level must be between zero and one.")
  if (!is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
      maxit < 1 || maxit != floor(maxit))
    .pls_abort("maxit must be a positive integer.")
  if (!is.character(mice_method) || length(mice_method) != 1L ||
      is.na(mice_method) || !nzchar(mice_method))
    .pls_abort("mice_method must be one mice method name, e.g. \"pmm\".")
  if (!is.numeric(em_tol) || length(em_tol) != 1L || !is.finite(em_tol) ||
      em_tol <= 0)
    .pls_abort("em_tol must be positive and finite.")
  if (!is.numeric(em_max_iter) || length(em_max_iter) != 1L ||
      !is.finite(em_max_iter) || em_max_iter < 1 ||
      em_max_iter != floor(em_max_iter))
    .pls_abort("em_max_iter must be a positive integer.")
  m <- as.integer(m); R <- as.integer(R); maxit <- as.integer(maxit)
  em_max_iter <- as.integer(em_max_iter)
  dots <- list(...)
  if (length(dots) && !method %in% c("mi_boot", "boot_mi"))
    .pls_abort("... arguments are passed to mice::mice() and only apply to ",
               "method = \"mi_boot\" or \"boot_mi\".")

  st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
  if (!is.null(seed)) set.seed(seed)

  audit <- pls_preprocess_audit(model, data, cluster = cluster, lang = lang)
  numeric_ok <- all(vapply(data[vars], function(z)
    is.numeric(z) && !is.complex(z) && is.null(dim(z)) && !is.factor(z),
    logical(1)))
  X <- if (numeric_ok) as.matrix(data[vars]) else NULL
  if (!is.null(X) && any(is.infinite(X)))
    .pls_abort("Infinite indicator values are not missing values; resolve ",
               "them explicitly before pls_missing().")
  if (method != "audit" && !numeric_ok)
    .pls_abort("Treatment methods require numeric indicators; use ",
               "method = \"audit\" for non-numeric indicators.")
  if (!is.null(X)) {
    obs_var <- apply(X, 2L, function(z) stats::var(z[is.finite(z)]))
    if (any(!is.finite(obs_var) | obs_var <= .Machine$double.eps))
      .pls_abort("Zero or undefined observed variance in indicator(s): ",
                 paste(vars[!is.finite(obs_var) |
                            obs_var <= .Machine$double.eps],
                       collapse = ", "), ".")
  }

  # ---- audit extension -----------------------------------------------------
  construct_of <- stats::setNames(rep(NA_character_, length(vars)), vars)
  for (cst in model$measurement$constructs)
    for (ind in cst$indicators)
      if (is.na(construct_of[ind])) construct_of[ind] <- cst$name
  ind_tab <- audit$indicators
  audit_table <- data.frame(
    indicator = ind_tab$indicator,
    construct = unname(construct_of[ind_tab$indicator]),
    type = ind_tab$type,
    n_missing = ind_tab$n_missing,
    pct_missing = 100 * ind_tab$n_missing / nrow(data),
    n_observed = ind_tab$n_observed,
    mean_observed = ind_tab$mean, sd_observed = ind_tab$sd,
    max_abs_smd = NA_real_, smd_with = NA_character_,
    stringsAsFactors = FALSE)
  patterns <- audit$patterns
  patterns$pct <- 100 * patterns$n / nrow(data)
  patterns <- patterns[order(-patterns$n), , drop = FALSE]
  rownames(patterns) <- NULL
  case_counts <- table(audit$row_map$n_missing)
  cases <- data.frame(
    n_missing = as.integer(names(case_counts)),
    n_cases = as.integer(case_counts),
    pct_cases = 100 * as.integer(case_counts) / nrow(data))
  mechanism <- list(little = list(statistic = NA_real_, df = NA_integer_,
                                  p_value = NA_real_, status = "not_run"),
                    verdict = "not_testable")
  em_audit <- NULL
  any_missing <- any(ind_tab$n_missing > 0L)
  if (numeric_ok && any_missing) {
    em_audit <- tryCatch(.pls_em_normal(X, tol = em_tol,
                                       max_iter = em_max_iter),
                         error = function(e) NULL)
    if (!is.null(em_audit)) {
      mechanism$little <- .pls_little_test(X, em_audit)
      mechanism$verdict <- if (!identical(mechanism$little$status, "tested"))
        "not_testable" else if (mechanism$little$p_value < 0.05)
        "mcar_rejected_mar_or_mnar" else "consistent_with_mcar"
    }
    # Missingness--observed associations (standardized mean differences).
    for (j in seq_along(vars)) {
      if (!anyNA(X[, j]) || all(is.na(X[, j]))) next
      smds <- vapply(setdiff(seq_along(vars), j), function(k) {
        ok <- is.finite(X[, k])
        g1 <- X[ok & is.na(X[, j]), k]; g0 <- X[ok & !is.na(X[, j]), k]
        if (length(g1) < 2L || length(g0) < 2L) return(NA_real_)
        sp <- sqrt(((length(g1) - 1) * stats::var(g1) +
                    (length(g0) - 1) * stats::var(g0)) /
                   (length(g1) + length(g0) - 2))
        if (!is.finite(sp) || sp <= .Machine$double.eps) NA_real_ else
          (mean(g1) - mean(g0)) / sp
      }, numeric(1))
      if (any(is.finite(smds))) {
        best <- which.max(abs(smds))
        audit_table$max_abs_smd[j] <- abs(smds[best])
        audit_table$smd_with[j] <-
          vars[setdiff(seq_along(vars), j)][best]
      }
    }
  } else if (!any_missing) {
    mechanism$verdict <- "no_missing"
  }
  mechanism$max_pct_missing <- max(audit_table$pct_missing)
  mechanism$pct_cases_incomplete <-
    100 * mean(audit$row_map$n_missing > 0L)

  cautions <- audit$cautions
  cautions <- c(cautions, tx(
    "Mechanism diagnostics do not identify MAR versus MNAR: rejecting Little's MCAR test is consistent with both, and not rejecting it does not prove MCAR.",
    "Diagn\u00f3sticos de mecanismo n\u00e3o identificam MAR versus MNAR: rejeitar o teste MCAR de Little \u00e9 compat\u00edvel com ambos, e n\u00e3o rejeitar n\u00e3o prova MCAR."))
  if (mechanism$max_pct_missing > 10)
    cautions <- c(cautions, tx(
      "More than 10% missing in at least one indicator: deletion methods are generally unreliable in this range (Liu et al., 2025).",
      "Mais de 10% de aus\u00eancia em pelo menos um indicador: m\u00e9todos de dele\u00e7\u00e3o s\u00e3o geralmente n\u00e3o confi\u00e1veis nessa faixa (Liu et al., 2025)."))
  if (!is.null(cluster))
    cautions <- c(cautions, tx(
      "cluster only changes bootstrap resampling; the imputation/EM model does not model clustered missingness.",
      "cluster apenas altera a reamostragem bootstrap; o modelo de imputa\u00e7\u00e3o/EM n\u00e3o modela aus\u00eancia agrupada."))

  settings <- list(method = method, m = m, R = R, seed = seed, level = level,
                   cluster = cluster, maxit = maxit,
                   mice_method = mice_method, em_tol = em_tol,
                   em_max_iter = em_max_iter, lang = lang,
                   n_rows = nrow(data), indicators = vars,
                   mice_version = if (method %in% c("mi_boot", "boot_mi") &&
                                      requireNamespace("mice", quietly = TRUE))
                     as.character(utils::packageVersion("mice"))
                     else NA_character_)

  if (method == "audit") {
    return(structure(list(
      method = method, table = audit_table, audit = audit,
      patterns = patterns, cases = cases, mechanism = mechanism,
      em = if (is.null(em_audit)) NULL else
        em_audit[c("mu", "Sigma", "iterations", "converged",
                   "final_change", "loglik", "n_patterns",
                   "ridge_applied")],
      imputations = NULL, bootstrap = NULL, draws = NULL,
      cautions = cautions, settings = settings),
      class = "plssem_missing"))
  }

  # Bootstrap resampling units.
  units <- if (is.null(cluster)) as.list(seq_len(nrow(data))) else
    unname(split(seq_len(nrow(data)), data[[cluster]]))
  resample_rows <- function() {
    picked <- sample.int(length(units), length(units), replace = TRUE)
    unlist(units[picked], use.names = FALSE)
  }

  draws <- NULL; boot_diag <- list(R_requested = R, n_replicates = 0L,
                                   n_failed = 0L)
  imp_diag <- NULL; em_diag <- NULL; point_res <- NULL
  n_used <- nrow(data)

  if (method %in% c("listwise", "mean", "em", "em_weight")) {
    point <- .pls_missing_fit_once(method, model, X, em_tol, em_max_iter)
    point_res <- point$res; n_used <- point$n_used
    pp <- .pls_missing_params(point_res)
    estimate <- pp$values; meta <- pp$meta
    if (!is.null(point$em)) {
      em_diag <- point$em[c("mu", "Sigma", "iterations", "converged",
                            "final_change", "loglik", "n_patterns",
                            "ridge_applied")]
      if (!isTRUE(point$em$converged))
        cautions <- c(cautions, tx(
          "EM did not reach the declared tolerance within em_max_iter; estimates are provisional.",
          "O EM n\u00e3o atingiu a toler\u00e2ncia declarada dentro de em_max_iter; as estimativas s\u00e3o provis\u00f3rias."))
      if (isTRUE(point$em$ridge_applied))
        cautions <- c(cautions, tx(
          "EM covariance needed an eigenvalue floor (near-singular indicators); interpret with care.",
          "A covari\u00e2ncia do EM exigiu piso de autovalores (indicadores quase singulares); interprete com cuidado."))
    }
    if (R > 0L) {
      draws <- matrix(NA_real_, R, length(estimate),
                      dimnames = list(NULL, names(estimate)))
      em_start <- if (!is.null(point$em))
        list(mu = point$em$mu, Sigma = point$em$Sigma) else NULL
      for (b in seq_len(R)) {
        rows <- resample_rows()
        fit_b <- tryCatch(
          .pls_missing_fit_once(method, model, X[rows, , drop = FALSE],
                                em_tol, em_max_iter, em_start = em_start),
          error = function(e) NULL)
        if (is.null(fit_b) || !isTRUE(fit_b$res$converged)) {
          boot_diag$n_failed <- boot_diag$n_failed + 1L
          next
        }
        vals <- .pls_missing_params(fit_b$res)$values[names(estimate)]
        draws[b, ] <- .pls_missing_align(vals, meta, estimate)
      }
      boot_diag$n_replicates <- R
    }
  } else {
    # MI methods via mice.
    imp <- .pls_mice_impute(X, m, maxit, mice_method, dots)
    point_vals <- lapply(imp$datasets, function(df) {
      res <- .pls_native_fit(model, df, na_action = "fail")
      .pls_missing_params(res)
    })
    meta <- point_vals[[1L]]$meta
    mat <- do.call(rbind, lapply(point_vals, function(z) z$values))
    # Align each imputation to the first before averaging.
    for (i in seq_len(nrow(mat)))
      mat[i, ] <- .pls_missing_align(mat[i, ], meta, mat[1L, ])
    estimate <- colMeans(mat)
    between_var <- apply(mat, 2L, stats::var)
    within_var <- stats::setNames(rep(NA_real_, length(estimate)),
                                  names(estimate))
    imp_diag <- list(m = m, maxit = maxit, mice_method = mice_method,
                     warnings = imp$warnings,
                     no_missing = imp$no_missing,
                     point_estimates = mat,
                     between_var = between_var, within_var = within_var,
                     pooling = paste0(
                       "point = mean over m imputations; interval = ",
                       "percentile of pooled bootstrap draws; Rubin ",
                       "rules not used"))
    if (length(imp$warnings))
      cautions <- c(cautions, tx(
        paste0("mice reported warnings during imputation: ",
               paste(utils::head(imp$warnings, 3L), collapse = " | ")),
        paste0("O mice relatou avisos durante a imputa\u00e7\u00e3o: ",
               paste(utils::head(imp$warnings, 3L), collapse = " | "))))
    if (R > 0L && method == "mi_boot") {
      per <- max(1L, as.integer(ceiling(R / m)))
      total <- per * m
      draws <- matrix(NA_real_, total, length(estimate),
                      dimnames = list(NULL, names(estimate)))
      boot_vars <- matrix(NA_real_, m, length(estimate))
      row_i <- 0L
      for (i in seq_len(m)) {
        Xi <- as.matrix(imp$datasets[[i]])
        block <- matrix(NA_real_, per, length(estimate))
        for (b in seq_len(per)) {
          row_i <- row_i + 1L
          rows <- resample_rows()
          fit_b <- tryCatch(
            .pls_native_fit(model,
                            as.data.frame(Xi[rows, , drop = FALSE],
                                          check.names = FALSE),
                            na_action = "fail"),
            error = function(e) NULL)
          if (is.null(fit_b) || !isTRUE(fit_b$converged)) {
            boot_diag$n_failed <- boot_diag$n_failed + 1L
            next
          }
          vals <- .pls_missing_params(fit_b)$values[names(estimate)]
          block[b, ] <- .pls_missing_align(vals, meta, estimate)
          draws[row_i, ] <- block[b, ]
        }
        boot_vars[i, ] <- apply(block, 2L, function(z)
          if (sum(is.finite(z)) >= 2L) stats::var(z[is.finite(z)])
          else NA_real_)
      }
      imp_diag$within_var <- stats::setNames(
        colMeans(boot_vars, na.rm = TRUE), names(estimate))
      boot_diag$n_replicates <- total
      boot_diag$per_imputation <- per
    }
    if (R > 0L && method == "boot_mi") {
      draws <- matrix(NA_real_, R, length(estimate),
                      dimnames = list(NULL, names(estimate)))
      for (b in seq_len(R)) {
        rows <- resample_rows()
        fit_b <- tryCatch({
          imp_b <- .pls_mice_impute(X[rows, , drop = FALSE], 1L, maxit,
                                    mice_method, dots)
          .pls_native_fit(model, imp_b$datasets[[1L]], na_action = "fail")
        }, error = function(e) NULL)
        if (is.null(fit_b) || !isTRUE(fit_b$converged)) {
          boot_diag$n_failed <- boot_diag$n_failed + 1L
          next
        }
        vals <- .pls_missing_params(fit_b)$values[names(estimate)]
        draws[b, ] <- .pls_missing_align(vals, meta, estimate)
      }
      boot_diag$n_replicates <- R
    }
  }

  tab <- .pls_missing_table(meta, estimate, draws, level)
  if (any(tab$status == "insufficient_draws"))
    cautions <- c(cautions, tx(
      "Some intervals were suppressed: fewer than 20 valid draws or under 90% valid replicates.",
      "Alguns intervalos foram suprimidos: menos de 20 r\u00e9plicas v\u00e1lidas ou validade abaixo de 90%."))

  method_cautions <- switch(method,
    listwise = tx(
      "Listwise deletion is a labelled reference method: it is unbiased only under MCAR (for these estimands) and discards incomplete cases.",
      "A dele\u00e7\u00e3o listwise \u00e9 um m\u00e9todo de refer\u00eancia rotulado: \u00e9 n\u00e3o viesada apenas sob MCAR (para estes estimandos) e descarta casos incompletos."),
    mean = tx(
      "Mean replacement is a labelled reference method: it attenuates variances/covariances and understates uncertainty; do not use it for inference.",
      "A substitui\u00e7\u00e3o pela m\u00e9dia \u00e9 um m\u00e9todo de refer\u00eancia rotulado: atenua vari\u00e2ncias/covari\u00e2ncias e subestima a incerteza; n\u00e3o a use para infer\u00eancia."),
    em = tx(
      "EM single imputation of conditional means assumes multivariate normality under MAR and shrinks imputed-cell variance; bootstrap intervals tend to be optimistic. Prefer em_weight or MI for inference.",
      "A imputa\u00e7\u00e3o \u00fanica EM por m\u00e9dias condicionais assume normalidade multivariada sob MAR e encolhe a vari\u00e2ncia das c\u00e9lulas imputadas; os intervalos bootstrap tendem a ser otimistas. Prefira em_weight ou MI para infer\u00eancia."),
    em_weight = tx(
      "EM-weighting assumes multivariate normality under MAR; PLS is computed on the EM expected-sufficient-statistics correlation matrix (declared definition), so construct scores are unavailable.",
      "O EM-weighting assume normalidade multivariada sob MAR; o PLS \u00e9 calculado sobre a matriz de correla\u00e7\u00e3o das estat\u00edsticas suficientes esperadas do EM (defini\u00e7\u00e3o declarada), logo escores de construto n\u00e3o est\u00e3o dispon\u00edveis."),
    mi_boot = tx(
      "MI-Boot pooling: percentile of pooled within-imputation bootstrap draws; Rubin rules are not used (incompatible with bootstrap PLS inference; Venturini et al. preprint, not peer reviewed). Imputation assumes MAR given the model indicators.",
      "Pooling MI-Boot: percentil dos draws bootstrap agrupados dentro das imputa\u00e7\u00f5es; as regras de Rubin n\u00e3o s\u00e3o usadas (incompat\u00edveis com a infer\u00eancia bootstrap do PLS; preprint de Venturini et al., n\u00e3o revisado por pares). A imputa\u00e7\u00e3o assume MAR dados os indicadores do modelo."),
    boot_mi = tx(
      "Boot-MI pooling: percentile of bootstrap-then-impute draws; Rubin rules are not used (incompatible with bootstrap PLS inference; Venturini et al. preprint, not peer reviewed). Imputation assumes MAR given the model indicators.",
      "Pooling Boot-MI: percentil dos draws bootstrap-depois-imputa; as regras de Rubin n\u00e3o s\u00e3o usadas (incompat\u00edveis com a infer\u00eancia bootstrap do PLS; preprint de Venturini et al., n\u00e3o revisado por pares). A imputa\u00e7\u00e3o assume MAR dados os indicadores do modelo."))
  cautions <- c(cautions, method_cautions, tx(
    "No method here is consistent under MNAR without an explicit selection or pattern-mixture model.",
    "Nenhum m\u00e9todo aqui \u00e9 consistente sob MNAR sem um modelo expl\u00edcito de sele\u00e7\u00e3o ou pattern-mixture."))

  settings$n_used <- n_used
  structure(list(
    method = method, table = tab, audit_table = audit_table, audit = audit,
    patterns = patterns, cases = cases, mechanism = mechanism,
    em = em_diag, imputations = imp_diag, bootstrap = boot_diag,
    draws = draws, point = point_res, cautions = cautions,
    settings = settings),
    class = "plssem_missing")
}

#' Print a missing-data audit/treatment result
#'
#' @param x A `plssem_missing` object from [pls_missing()].
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "YIELD")))
#' d$leaf_n <- NULL
#' d$grain_yield[seq(4, nrow(d), by = 9)] <- NA
#' print(pls_missing(m, d, method = "audit"))
#' @export
print.plssem_missing <- function(x, ...) {
  cat("<plsSEMflow missing-data ", x$method, ">\n", sep = "")
  cat("Mechanism diagnostic:", x$mechanism$verdict,
      "| max missing:", round(x$mechanism$max_pct_missing, 1), "%\n")
  print(x$table, row.names = FALSE)
  invisible(x)
}
