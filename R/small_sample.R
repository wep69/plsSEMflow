#' Experimental ridge structural regression from a correlation matrix
#'
#' Computes a sensitivity path for one structural equation using an explicitly
#' supplied correlation matrix. This is not a complete regularized PLSc fit.
#' @param correlation Named square numeric correlation matrix including the
#'   outcome and predictors. For PLSc sensitivity, supply verified consistent
#'   correlations from a common-factor fit, not raw indicator correlations.
#' @param outcome Single outcome column name.
#' @param predictors Unique predictor column names, distinct from outcome.
#' @param lambda Nonnegative finite penalty values specified prospectively.
#' @return Data frame of ridge coefficients and spectral diagnostics per penalty.
#' @details Solves (Rxx + lambda I) beta = rxy. No automatic matrix repair,
#'   tuning, confidence intervals, significance tests, or prediction claims.
#'   Singular predictor matrices require positive penalties; indefinite input
#'   is refused. Penalized estimates are biased and are not ordinary PLSc.
#' @references Jung, S. and Park, J. (2018). Consistent partial least squares
#'   path modeling via regularization. \doi{10.3389/fpsyg.2018.00174}.
#' @examples
#' C <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.3, 0.4, 0.3, 1), 3, 3,
#'             dimnames = list(c("X", "Z", "Y"), c("X", "Z", "Y")))
#' pls_ridge_structural(C, "Y", c("X", "Z"), lambda = c(0, 0.5))
#' @export
pls_ridge_structural <- function(correlation, outcome, predictors,
                                 lambda = c(0, 0.01, 0.1, 1)) {
  if (!is.matrix(correlation) || !is.numeric(correlation) ||
      nrow(correlation) != ncol(correlation) || nrow(correlation) < 2L ||
      any(!is.finite(correlation))) .pls_abort("Supply a finite square correlation matrix.")
  nm <- colnames(correlation)
  if (is.null(nm) || !identical(rownames(correlation), nm) ||
      anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm))
    .pls_abort("Correlation matrix requires matching unique row and column names.")
  if (!is.character(outcome) || length(outcome) != 1L || is.na(outcome) ||
      !outcome %in% nm || !is.character(predictors) || !length(predictors) ||
      anyNA(predictors) || anyDuplicated(predictors) ||
      !all(predictors %in% nm) || outcome %in% predictors)
    .pls_abort("Specify distinct named outcome and predictor columns.")
  if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) ||
      any(!is.finite(lambda) | lambda < 0)) .pls_abort("lambda must be finite and nonnegative.")
  tol <- 1e-8
  if (max(abs(correlation - t(correlation))) > tol ||
      max(abs(diag(correlation) - 1)) > tol || max(abs(correlation)) > 1 + tol)
    .pls_abort("Input must be a symmetric correlation matrix with unit diagonal.")
  # Accept rounding-level asymmetry only; do not project indefinite matrices.
  C <- (correlation + t(correlation)) / 2
  min_full <- min(eigen(C, symmetric = TRUE, only.values = TRUE)$values)
  if (min_full < -tol) .pls_abort("Correlation matrix is indefinite; investigate the measurement fit. No automatic repair is applied.")
  A <- C[predictors, predictors, drop = FALSE]
  b <- C[predictors, outcome]
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  ans <- lapply(lambda, function(lam) {
    shifted <- ev + lam
    ok <- min(shifted) > tol * max(1, max(shifted))
    beta <- rep(NA_real_, length(predictors))
    if (ok) beta <- tryCatch(as.numeric(solve(A + diag(lam, nrow(A)), b)),
                             error = function(e) rep(NA_real_, length(predictors)))
    status <- if (all(is.finite(beta))) "ok" else "singular_or_ill_conditioned"
    data.frame(from = predictors, to = outcome, lambda = lam, estimate = beta,
               min_eigen_correlation = min_full, min_eigen_penalized = min(shifted),
               condition_number = if (min(shifted) > 0) max(shifted) / min(shifted) else Inf,
               status = status, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, ans); rownames(out) <- NULL
  if (any(out$status != "ok")) .pls_warn("Some penalties yielded undefined coefficients; inspect status.")
  out
}

#' Prospective Monte Carlo assessment for small-sample models
#'
#' Runs a user-specified data-generating and estimation procedure independently
#' for each scenario and repetition. All data are simulated, not observed.
#' @param scenarios Data frame with unique character scenario_id and finite
#'   numeric truth (the target estimand); optional additional design columns.
#' @param simulate_fit Function receiving one scenario row and returning a
#'   numeric vector with named estimate, conf_low and conf_high. Use NA for an
#'   unavailable interval; throw an error for failed or nonconverged fits.
#' @param M Number of independent simulation repetitions per scenario (at least 2).
#' @param seed Positive integer master seed. RNG state and kind are restored.
#' @param null Finite scalar null value for two-sided interval exclusion.
#' @return List with summary, individual draws, scenarios, and settings.
#' @details Bias and RMSE condition on finite estimates. Coverage and null
#'   exclusion condition on valid intervals; lower and upper failure bounds use
#'   all attempted repetitions. Exclusion is power only under an alternative,
#'   or type I error under the null, for a calibrated interval procedure.
#'   Exact binomial Monte Carlo intervals describe simulation uncertainty, not
#'   sampling uncertainty of a single fitted model. Warnings and errors are
#'   retained; no automatic reruns or replacement of failed replicates.
#' @references Morris, T. P., White, I. R. and Crowther, M. J. (2019).
#'   Using simulation studies to evaluate statistical methods.
#'   \doi{10.1002/sim.8086}.
#' @examples
#' scenarios <- data.frame(scenario_id = "n30", truth = 0.3, n = 30L)
#' simulate_fit <- function(s) {
#'   x <- stats::rnorm(s$n)
#'   y <- s$truth * x + sqrt(1 - s$truth^2) * stats::rnorm(s$n)
#'   c(estimate = stats::cor(x, y), conf_low = NA_real_,
#'     conf_high = NA_real_)
#' }
#' mc <- pls_mc_small_sample(scenarios, simulate_fit, M = 20, seed = 1)
#' mc$summary[, c("scenario_id", "bias", "rmse")]
#' @export
pls_mc_small_sample <- function(scenarios, simulate_fit, M = 1000L,
                                seed = 260819L, null = 0) {
  if (!is.data.frame(scenarios) || !nrow(scenarios) || anyDuplicated(names(scenarios)) ||
      !all(c("scenario_id", "truth") %in% names(scenarios)) ||
      !is.character(scenarios$scenario_id) || anyNA(scenarios$scenario_id) ||
      any(!nzchar(scenarios$scenario_id)) || anyDuplicated(scenarios$scenario_id) ||
      !is.numeric(scenarios$truth) || !is.null(dim(scenarios$truth)) || any(!is.finite(scenarios$truth)))
    .pls_abort("scenarios must have unique character scenario_id and finite numeric truth columns.")
  if (!is.function(simulate_fit)) .pls_abort("simulate_fit must be a function.")
  whole <- function(x, lower) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= lower && x <= .Machine$integer.max && x == floor(x)
  if (!whole(M, 2) || !whole(seed, 1) || as.double(M) * nrow(scenarios) > .Machine$integer.max)
    .pls_abort("Invalid M, seed or total simulation count.")
  if (!is.numeric(null) || length(null) != 1L || !is.finite(null)) .pls_abort("null must be finite scalar.")
  old_kind <- RNGkind(); old_state <- .pls_rng_save()
  on.exit({do.call(RNGkind, as.list(old_kind)); .pls_rng_restore(old_state)}, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  seeds <- sample.int(.Machine$integer.max, as.integer(M * nrow(scenarios)))
  draws <- vector("list", length(seeds)); k <- 0L
  for (i in seq_len(nrow(scenarios))) for (j in seq_len(M)) {
    k <- k + 1L
    # Isolate each repetition even if a callback changes the RNG configuration.
    RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(seeds[k])
    warnings <- character(); err <- ""
    val <- tryCatch(withCallingHandlers(simulate_fit(scenarios[i, , drop = FALSE]),
      warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")}),
      error = function(e) {err <<- conditionMessage(e); NULL})
    keys <- c("estimate", "conf_low", "conf_high")
    if (!is.numeric(val) || !is.null(dim(val)) || length(val) != 3L ||
        anyDuplicated(names(val)) || !setequal(names(val), keys)) {
      if (!nzchar(err)) err <- "Invalid callback result; expected three named numeric values."
      val <- stats::setNames(rep(NA_real_, 3L), keys)
    }
    est <- unname(val["estimate"]); lo <- unname(val["conf_low"]); hi <- unname(val["conf_high"])
    est_ok <- is.finite(est) && !nzchar(err)
    ci_ok <- est_ok && is.finite(lo) && is.finite(hi) && lo <= hi
    draws[[k]] <- data.frame(scenario_id = scenarios$scenario_id[i], repetition = j,
      seed = seeds[k], truth = scenarios$truth[i], estimate = est, conf_low = lo,
      conf_high = hi, estimate_ok = est_ok, interval_ok = ci_ok,
      error = err, warning = paste(warnings, collapse = " | "), stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, draws); rownames(d) <- NULL
  summarize_rate <- function(success, valid, prefix) {
    count <- sum(success); n <- sum(valid); total <- length(valid)
    p <- if (n) count/n else NA_real_
    ci <- if (n) stats::binom.test(count, n)$conf.int else c(NA_real_, NA_real_)
    stats::setNames(c(p, if (n) sqrt(p*(1-p)/n) else NA_real_, ci,
                     count/total, (count + total-n)/total),
                    paste0(prefix, c("", "_mcse", "_mc_low", "_mc_high", "_lower_all", "_upper_all")))
  }
  summ <- lapply(seq_len(nrow(scenarios)), function(i) {
    z <- d[d$scenario_id == scenarios$scenario_id[i], , drop = FALSE]; t <- scenarios$truth[i]
    good <- z$estimate_ok; valid <- z$interval_ok
    e <- z$estimate[good] - t
    covered <- valid & z$conf_low <= t & z$conf_high >= t
    rejected <- valid & (z$conf_low > null | z$conf_high < null)
    r <- c(summarize_rate(covered, valid, "coverage"), summarize_rate(rejected, valid, "null_exclusion"))
    data.frame(scenario_id = scenarios$scenario_id[i], truth = t, attempted = nrow(z),
      estimates_valid = sum(good), intervals_valid = sum(valid),
      estimate_failure_fraction = mean(!good), interval_failure_fraction = mean(!valid),
      bias = if (length(e)) mean(e) else NA_real_,
      bias_mcse = if (length(e) > 1L) stats::sd(e)/sqrt(length(e)) else NA_real_,
      rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
      mean_interval_width = if (any(valid)) mean(z$conf_high[valid]-z$conf_low[valid]) else NA_real_,
      as.list(r), check.names = FALSE, stringsAsFactors = FALSE)
  })
  list(summary = do.call(rbind, summ), draws = d, scenarios = scenarios,
       settings = list(M = M, seed = seed, null = null, mc_interval_level = 0.95,
                       simulated = TRUE, rng = c("Mersenne-Twister", "Inversion", "Rejection")))
}
