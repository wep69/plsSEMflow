#' Approximate prospective sample size for PLS-SEM
#'
#' Uses the inverse square root heuristic of Kock and Hadaya (2018),
#' with a fixed directional 5% significance level and 80% target power.
#' This is not an exact power calculation or a model adequacy certificate.
#' @param beta_min Numeric vector of smallest scientifically relevant absolute
#'   standardized path magnitudes, specified prospectively, in (0, 1].
#' @param n_independent Optional positive integer count of independent units
#'   available or planned. Not the number of repeated observations.
#' @return Data frame of effect scenarios, approximate required sample sizes,
#'   independent units and shortfall (NA if no count was supplied).
#' @details The directional approximation uses ceiling((2.486 / beta_min)^2).
#'   It does not account for indicator reliability, dependence, model complexity,
#'   missingness, multiple testing, or two-sided inference. Use model-specific
#'   simulation for final planning. Do not substitute observed coefficients for
#'   prospectively specified effects or interpret shortfall zero as validation.
#' @references Kock, N. and Hadaya, P. (2018). Minimum sample size estimation
#'   in PLS-SEM. \doi{10.1111/isj.12131}.
#' @examples
#' pls_sample_size(c(0.2, 0.3, 0.5), n_independent = 30)
#' @export
pls_sample_size <- function(beta_min, n_independent = NULL) {
  if (!is.numeric(beta_min) || !is.null(dim(beta_min)) || !length(beta_min) ||
      any(!is.finite(beta_min) | beta_min <= 0 | beta_min > 1)) {
    .pls_abort("beta_min must contain finite prospective absolute effects in (0, 1].")
  }
  if (!is.null(n_independent) && (!is.numeric(n_independent) ||
      length(n_independent) != 1L || !is.finite(n_independent) ||
      n_independent < 1 || n_independent != floor(n_independent))) {
    .pls_abort("n_independent must be a positive integer count of independent units.")
  }
  required <- ceiling((2.486 / beta_min)^2)
  if (any(!is.finite(required) | required > 2^53 - 1)) {
    .pls_abort("Effect too small to represent the required sample size accurately.")
  }
  n <- if (is.null(n_independent)) NA_real_ else as.numeric(n_independent)
  data.frame(beta_min = as.numeric(beta_min), n_required_approx = required,
             n_independent = n, shortfall_approx = pmax(0, required - n),
             alpha_directional = 0.05, target_power = 0.80,
             method = "inverse_square_root_heuristic", stringsAsFactors = FALSE)
}
