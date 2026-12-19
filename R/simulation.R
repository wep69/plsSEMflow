# Simulation and validation ------------------------------------------------

#' Simulate agronomic PLS-SEM teaching data from a model
#'
#' Generates continuous manifest variables from a recursive construct model.
#' It is intended for method validation, teaching, power/sensitivity studies,
#' and frozen regression tests, not for replacing real agronomic observations.
#'
#' @param model A `plssem_model` with acyclic direct/mediation paths.
#' @param n Number of observations.
#' @param path_values Optional named numeric vector using labels such as
#'   `"SOIL -> NUTR"`. Unspecified paths default to `0.35`.
#'
#'   These are coefficients before standardization of endogenous latent scores.
#'   For one parent with population variance one, the standardized latent
#'   reference is beta / sqrt(beta^2 + structural_noise^2). For several parents
#'   their covariance enters the denominator. The sample latent correlation
#'   matrix ("implied_cor") is not the population reference. The latter is
#'   returned in "population_latent_cor" and "population_latent_paths".
#'   Manifest measurement noise and score construction change the estimand;
#'   ordinary PLS-PM is not consistent common-factor PLSc.
#' @param loading Loading magnitude for reflective indicators.
#' @param weight Weight magnitude for composite/formative indicators.
#' @param indicator_noise Standard deviation of indicator noise.
#' @param structural_noise Standard deviation of structural disturbances.
#' @param seed Optional random seed.
#' @return A data frame with manifest variables and latent-score attributes.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' sim <- pls_simulate(m, n = 60, seed = 1,
#'   path_values = c("SOIL -> NUTR" = 0.5, "NUTR -> YIELD" = 0.4))
#' head(sim)
#' attr(sim, "population_latent_paths")
#' @export
pls_simulate <- function(model, n = 300L, path_values = NULL, loading = 0.80,
                         weight = 0.55, indicator_noise = 0.60,
                         structural_noise = 1, seed = NULL) {
  .pls_validate_model(model)
  if (.pls_is_advanced(model)) .pls_abort("Simulation helper supports recursive linear first-order models only.")
  inds_all <- unlist(lapply(model$measurement$constructs, `[[`, "indicators"), use.names=FALSE)
  if (anyDuplicated(inds_all)) .pls_abort("Simulation helper requires disjoint indicator blocks.")
  if (!is.numeric(n) || length(n)!=1L || !is.finite(n) || n<20 || n> .Machine$integer.max || n!=floor(n))
    .pls_abort("n must be an integer of at least 20 for this simulation helper.")
  n <- as.integer(n)
  scalar <- function(z) is.numeric(z) && length(z)==1L && is.finite(z)
  if (!scalar(loading) || !scalar(weight) || !scalar(indicator_noise) || !scalar(structural_noise) ||
      indicator_noise<0 || structural_noise<0) .pls_abort("Simulation coefficients and nonnegative noise SDs must be finite scalars.")
  .pls_st <- .pls_rng_save(); on.exit(.pls_rng_restore(.pls_st), add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  cn <- .pls_construct_names(model)
  p <- .pls_paths_df(model)
  ref <- .pls_sim_population_reference(model, path_values, structural_noise)
  A <- matrix(0, length(cn), length(cn), dimnames = list(cn, cn))
  if (nrow(p)) {
    for (i in seq_len(nrow(p))) A[p$to[i], p$from[i]] <- 1
  }
  # Kahn topological ordering; recursive models only.
  indeg <- rowSums(A != 0)
  queue <- cn[indeg == 0]
  ord <- character()
  while (length(queue)) {
    u <- queue[1]; queue <- queue[-1]
    ord <- c(ord, u)
    children <- rownames(A)[A[, u] != 0]
    for (v in children) {
      indeg[v] <- indeg[v] - 1
      if (indeg[v] == 0) queue <- c(queue, v)
    }
  }
  if (length(ord) != length(cn)) .pls_abort("pls_simulate() currently requires an acyclic structural model.")

  eta <- matrix(NA_real_, n, length(cn), dimnames = list(NULL, cn))
  for (k in ord) {
    parents <- colnames(A)[A[k, ] != 0]
    if (!length(parents)) {
      eta[, k] <- stats::rnorm(n)
    } else {
      pred <- rep(0, n)
      for (pa in parents) {
        key <- paste(pa, "->", k)
        beta <- ref$paths$generator_coefficient[match(key, ref$paths$path)]
        pred <- pred + beta * eta[, pa]
      }
      eta[, k] <- pred + stats::rnorm(n, sd = structural_noise)
      if (!is.finite(stats::sd(eta[, k])) || stats::sd(eta[, k]) <= .Machine$double.eps)
        .pls_abort("Degenerate simulated latent score: ", k)
      eta[, k] <- .pls_std_vec(eta[, k])
    }
  }

  out <- list()
  for (cs in model$measurement$constructs) {
    if (identical(cs$type, "higher_order")) next
    inds <- cs$indicators
    for (j in seq_along(inds)) {
      coef <- if (identical(cs$type, "reflective")) loading else weight
      # Give indicators mild heterogeneous strength to avoid artificial equality.
      coef_j <- max(0.20, min(0.95, coef + (j - (length(inds)+1)/2) * 0.025))
      out[[inds[j]]] <- coef_j * eta[, cs$name] + stats::rnorm(n, sd = indicator_noise)
    }
  }
  dat <- as.data.frame(out, check.names = FALSE)
  attr(dat, "latent_scores") <- as.data.frame(eta)
  # The correlations the data actually carry. Because eta is standardized after
  # each structural equation, these differ from the requested coefficients;
  # reporting both is what makes a recovery study honest.
  implied <- stats::cor(eta)
  attr(dat, "implied_cor") <- implied
  attr(dat, "population_latent_cor") <- ref$correlation
  attr(dat, "population_latent_paths") <- ref$paths
  attr(dat, "simulation") <- list(n=n, path_values=path_values, loading=loading,
                                  weight=weight, indicator_noise=indicator_noise,
                                  structural_noise=structural_noise, seed=seed,
                                  implied_cor=implied, reference_scope="population standardized latent DGP; not PLS score truth")
  dat
}

# Population limit of the latent DGP with independent standard-normal
# roots/disturbances and unit-variance parents. Sample standardization in the
# generator induces finite-sample deviations; this is not a PLS score target.
.pls_sim_population_reference <- function(model, path_values, structural_noise) {
  cn <- .pls_construct_names(model)
  p <- .pls_paths_df(model)
  keys <- if (nrow(p)) paste(p$from, "->", p$to) else character()
  if (!is.null(path_values) && (!is.numeric(path_values) || !is.null(dim(path_values)) ||
      any(!is.finite(path_values)) || (length(path_values) &&
      (is.null(names(path_values)) || anyNA(names(path_values)) ||
       anyDuplicated(names(path_values)) || !all(names(path_values) %in% keys)))))
    .pls_abort("path_values must be finite coefficients named by unique declared paths.")
  raw <- rep(.35, nrow(p)); names(raw) <- keys
  if (length(path_values)) raw[names(path_values)] <- path_values
  standardized <- rep(NA_real_, nrow(p))
  C <- matrix(0, length(cn), length(cn), dimnames=list(cn,cn))
  done <- character()
  for (k in .pls_topological(cn, p$from, p$to)) {
    ix <- which(p$to==k)
    if (length(ix)) {
      pa <- p$from[ix]; b <- raw[ix]
      variance <- drop(crossprod(b, C[pa,pa,drop=FALSE] %*% b)) + structural_noise^2
      if (!is.finite(variance) || variance <= .Machine$double.eps)
        .pls_abort("Degenerate population latent variance: ", k)
      standardized[ix] <- b/sqrt(variance)
      if (length(done)) {
        cv <- drop(C[done,pa,drop=FALSE] %*% standardized[ix])
        C[done,k] <- cv; C[k,done] <- cv
      }
    }
    C[k,k] <- 1
    done <- c(done,k)
  }
  list(correlation=C, paths=data.frame(path=keys, generator_coefficient=unname(raw),
    latent_reference=standardized, stringsAsFactors=FALSE))
}

#' Validate path recovery in a frozen simulation scenario
#'
#' Simulates one dataset from known generator coefficients, fits the native
#' engine, and compares path estimates and bootstrap intervals with the
#' standardized population latent reference.
#'
#' @param model Model specification.
#' @param n Number of simulated observations.
#' @param path_values Named generator coefficients before endogenous standardization.
#' @param R Bootstrap replications for interval coverage checks. Use a small
#'   value in unit tests and a larger value in method-validation studies.
#' @param seed Seed.
#' @param level Confidence level.
#' @return A validation object with deviations from the standardized population
#'   latent reference and interval inclusion indicators. The legacy columns
#'   truth, bias and covered refer to that reference, not a calibrated PLS score
#'   estimand. A single simulated dataset does not estimate coverage probability.
#' @details The generator_coefficient column retains the pre-standardization
#'   values. Measurement error and estimated scores can shift PLS-PM targets.
#'   For actual coverage studies use a prespecified estimand and independent
#'   simulation repetitions (see [pls_mc_small_sample()]).
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' vc <- pls_validation_case(m, n = 100,
#'   path_values = c("SOIL -> NUTR" = 0.5, "NUTR -> YIELD" = 0.4),
#'   R = 49, seed = 1)
#' vc$table
#' @export
pls_validation_case <- function(model, n = 500L, path_values, R = 499L,
                                seed = 260819L, level = 0.95) {
  if (!nrow(.pls_paths_df(model))) .pls_abort("Validation case requires at least one structural path.")
  dat <- pls_simulate(model, n=n, path_values=path_values, seed=seed)
  fit <- pls_fit(model, dat, engine="native")
  b <- pls_bootstrap(fit, R=R, seed=seed+1L, level=level)
  p <- fit$native$paths
  p$key <- paste(p$from, "->", p$to)
  ref <- attr(dat, "population_latent_paths")
  ref_id <- match(p$key, ref$path)
  truth <- ref$latent_reference[ref_id]
  bt <- b$table[b$table$component == "path", ]
  bt$key <- bt$label
  m <- match(p$key, bt$key)
  tab <- data.frame(
    path = p$key,
    truth = truth,
    estimate = p$estimate,
    bias = p$estimate - truth,
    conf_low = bt$conf_low[m],
    conf_high = bt$conf_high[m],
    covered = truth >= bt$conf_low[m] & truth <= bt$conf_high[m],
    generator_coefficient = ref$generator_coefficient[ref_id],
    target = "population_standardized_latent_reference",
    stringsAsFactors = FALSE
  )
  structure(list(data=dat, fit=fit, bootstrap=b, table=tab,
                 design=list(n=n,R=R,seed=seed,level=level,
                   target="population_standardized_latent_reference",
                   caution="Not the PLS score estimand; one run is not coverage probability.")),
            class="plssem_validation_case")
}

#' Compare numerically comparable engines
#'
#' Fits the same model using requested available engines and reports absolute
#' differences in structural path estimates where unified extraction is
#' possible. The native engine is the reference by default.
#'
#' @param model Model specification.
#' @param data Data frame.
#' @param engines Engines to compare.
#' @param tolerance Absolute numerical tolerance for a descriptive flag.
#' @param min_alignment Minimum absolute loading-vector cosine for orientation.
#' @details Inconclusive alignment yields NA flags; tolerance is not an equivalence test.
#' @return A cross-engine validation object.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' # Engines that are unavailable are reported as skipped.
#' vc <- pls_validate_cross_engine(m, d, engines = c("native", "cSEM"))
#' vc$status
#' vc$skipped
#' @export
pls_validate_cross_engine <- function(model, data, engines=c("native","cSEM"), tolerance=0.05, min_alignment=.8) {
  .pls_check_comparison_controls(min_alignment,tolerance)
  if(is.null(tolerance)) .pls_abort("tolerance must be a finite nonnegative number.")
  cmp <- pls_compare_engines(model,data,engines=engines,min_alignment=min_alignment)
  if(is.null(cmp$fits[["native"]])) .pls_abort("Cross-engine validation currently requires 'native' among successful engines.")
  d <- cmp$comparison
  if(nrow(d)) {
    d$native <- d$reference_estimate; d$other <- d$aligned_estimate
    d$within_tolerance <- ifelse(is.finite(d$abs_diff),d$abs_diff<=tolerance,NA)
  }
  skipped <- setdiff(setdiff(engines,"native"),if(nrow(d)) unique(d$engine) else character())
  structure(list(status=cmp$status,comparison=d,tolerance=tolerance,skipped=skipped,
    orientation=cmp$orientation,caution=cmp$caution),class="plssem_cross_validation")
}

.pls_extract_backend_paths <- function(fit) {
  tryCatch(pls_backend_table(fit,"paths"),error=function(e) NULL)
}

#' Print a simulation validation case
#'
#' Prints the simulation design and the path-recovery table of a
#' `plssem_validation_case` object.
#'
#' @param x A `plssem_validation_case`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' vc <- pls_validation_case(m, n = 100,
#'   path_values = c("SOIL -> NUTR" = 0.5, "NUTR -> YIELD" = 0.4),
#'   R = 49, seed = 1)
#' print(vc)
#' @export
print.plssem_validation_case <- function(x, ...) {
  cat("<plsSEMflow simulation validation case>\n")
  cat("n =", x$design$n, "| bootstrap R =", x$design$R, "\n")
  print(x$table, row.names=FALSE)
  invisible(x)
}

#' Print a cross-engine validation result
#'
#' Prints the engine status table and, when available, the aligned path
#' comparison of a `plssem_cross_validation` object.
#'
#' @param x A `plssem_cross_validation`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' vc <- pls_validate_cross_engine(m, d, engines = c("native", "cSEM"))
#' print(vc)
#' @export
print.plssem_cross_validation <- function(x, ...) {
  cat("<plsSEMflow cross-engine validation>\n")
  print(x$status, row.names=FALSE)
  if (nrow(x$comparison)) print(x$comparison, row.names=FALSE)
  invisible(x)
}
