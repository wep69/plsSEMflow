# Necessary condition analysis (NCA) and combined IPMA (cIPMA) --------------
# Native implementation from the published definitions: Dul (2016) ceiling
# lines, effect size d, permutation test and bottleneck table; Hauff, Richter,
# Sarstedt and Ringle (2024) cIPMA must-have/should-have combination; Becker,
# Richter, Ringle and Sarstedt (2026) NCA-ESSE sensitivity extension. No code
# from GPL engines is used; seminrExtras is only a Suggests cross-check.

.pls_nca_check_fit <- function(fit, what) {
  .pls_check_fit(fit)
  if (!identical(fit$engine, "native") || !isTRUE(fit$native$converged))
    .pls_abort(what, " requires a converged native fit (engine = \"native\"); ",
               "external-engine scores are not silently substituted.")
  invisible(TRUE)
}

.pls_nca_validate_args <- function(fit, target, predictors, ceiling, R, seed,
                                   level, steps, default_predictors) {
  cn <- .pls_construct_names(fit$model)
  if (!.pls_names_valid(target, scalar = TRUE) || !target %in% cn)
    .pls_abort("target must name one construct of the fitted model. Available: ",
               paste(cn, collapse = ", "), ".")
  if (is.null(predictors)) predictors <- default_predictors
  if (!.pls_names_valid(predictors) || anyDuplicated(predictors) ||
      !all(predictors %in% cn))
    .pls_abort("predictors must name distinct constructs of the fitted model. Available: ",
               paste(cn, collapse = ", "), ".")
  if (target %in% predictors)
    .pls_abort("target cannot also be a predictor in necessity analysis.")
  if (!length(predictors))
    .pls_abort("No predictor constructs are available for target '", target,
               "'; declare predictors explicitly or add structural paths into it.")
  if (!is.character(ceiling) || !length(ceiling) || anyDuplicated(ceiling) ||
      !all(ceiling %in% c("ce_fdh", "cr_fdh")))
    .pls_abort("ceiling must contain \"ce_fdh\" and/or \"cr_fdh\" without duplicates.")
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 0 ||
      R != floor(R) || R > .Machine$integer.max)
    .pls_abort("R must be a non-negative integer (0 disables the permutation test).")
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)))
    .pls_abort("seed must be NULL or one finite number.")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    .pls_abort("level must be between zero and one.")
  if (!is.numeric(steps) || length(steps) != 1L || !is.finite(steps) ||
      steps < 1 || steps != floor(steps) || steps > 1000L)
    .pls_abort("steps must be a positive integer no larger than 1000.")
  list(target = target, predictors = predictors, ceiling = ceiling,
       R = as.integer(R), steps = as.integer(steps))
}

# CE-FDH ceiling zone and scope for one predictor/outcome score pair.
# The ceiling is the non-decreasing step function c(x) = max{y_i : x_i <= x};
# the ceiling zone is the empty area between c(x) and y_max over the observed
# scope [x_min, x_max] x [y_min, y_max] (Dul, 2016).
.pls_nca_ce <- function(x, y) {
  o <- order(x, y); xs <- x[o]; ys <- y[o]
  cm <- cummax(ys)
  zone <- sum(diff(xs) * (max(y) - cm[-length(cm)]))
  scope <- (max(x) - min(x)) * (max(y) - min(y))
  corners <- which(!duplicated(cm))
  list(d = zone / scope, zone = zone, scope = scope,
       corner_x = xs[corners], corner_y = cm[corners], accuracy = 100)
}

# CR-FDH: ordinary least squares line through the CE-FDH corner points,
# clipped to the scope; zone integrated exactly over the linear pieces.
.pls_nca_cr <- function(x, y, ce) {
  scope <- ce$scope
  if (length(ce$corner_x) < 2L)
    return(list(d = NA_real_, zone = NA_real_, scope = scope,
                intercept = NA_real_, slope = NA_real_, accuracy = NA_real_))
  cx <- ce$corner_x; cy <- ce$corner_y
  slope <- stats::cov(cx, cy) / stats::var(cx)
  intercept <- mean(cy) - slope * mean(cx)
  xmin <- min(x); xmax <- max(x); ymin <- min(y); ymax <- max(y)
  breaks <- c(xmin, xmax)
  if (is.finite(slope) && slope != 0) {
    for (yy in c(ymin, ymax)) {
      xb <- (yy - intercept) / slope
      if (xb > xmin && xb < xmax) breaks <- c(breaks, xb)
    }
  }
  breaks <- sort(unique(breaks))
  height <- ymax - pmin(ymax, pmax(ymin, intercept + slope * breaks))
  zone <- sum(diff(breaks) * (height[-length(height)] + height[-1L]) / 2)
  list(d = zone / scope, zone = zone, scope = scope,
       intercept = intercept, slope = slope,
       accuracy = 100 * mean(y <= intercept + slope * x +
                               1e-12 * max(1, abs(y))))
}

.pls_nca_d <- function(x, y, ceiling) {
  ce <- .pls_nca_ce(x, y)
  if (ceiling == "ce_fdh") ce$d else .pls_nca_cr(x, y, ce)$d
}

.pls_nca_class <- function(d) {
  ifelse(!is.finite(d), NA_character_,
         ifelse(d <= 0, "none",
                ifelse(d < 0.1, "small",
                       ifelse(d < 0.3, "medium",
                              ifelse(d < 0.5, "large", "very_large")))))
}

# Joint empirical CDF values P(X <= x_i, Y >= y_i) for the ESSE extension.
# Offline dominance counting with a Fenwick tree over y ranks: O(n log n).
.pls_nca_ecdf <- function(x, y) {
  n <- length(x)
  yr <- match(y, sort(unique(y)))
  m <- max(yr)
  bit <- integer(m + 2L)
  bit_add <- function(i, delta) {
    while (i <= m + 1L) { bit[i] <<- bit[i] + delta; i <- i + bitwAnd(i, -i) }
  }
  bit_sum <- function(i) {  # count of ranks <= i
    s <- 0L
    while (i > 0L) { s <- s + bit[i]; i <- i - bitwAnd(i, -i) }
    s
  }
  out <- integer(n)
  o <- order(x)
  xs <- x[o]
  starts <- which(c(TRUE, diff(xs) != 0))
  ends <- c(starts[-1L] - 1L, n)
  inserted <- 0L
  for (g in seq_along(starts)) {
    idx <- o[starts[g]:ends[g]]
    # Previous groups have strictly smaller x; within the group x ties count.
    for (i in idx)
      out[i] <- (inserted - bit_sum(yr[i] - 1L)) + sum(y[idx] >= y[i])
    for (i in idx) bit_add(yr[i], 1L)
    inserted <- inserted + length(idx)
  }
  out / n
}

.pls_nca_esse <- function(x, y, predictor, ceiling, thresholds) {
  ecdf <- .pls_nca_ecdf(x, y)
  rows <- lapply(thresholds, function(t) {
    keep <- ecdf > t
    d <- if (sum(keep) >= 3L &&
             diff(range(x[keep])) > 0 && diff(range(y[keep])) > 0)
      .pls_nca_d(x[keep], y[keep], ceiling) else NA_real_
    benchmark <- if (t > 0) t * (1 - log(t)) else 0
    data.frame(predictor = predictor, ceiling = ceiling, threshold = t,
               n_kept = sum(keep), d = d, benchmark = benchmark,
               delta = d - benchmark, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.pls_nca_bottleneck <- function(x, y, predictor, ceiling, steps, cr) {
  levels <- seq(0, 100, by = 100 / steps)
  xmin <- min(x); xmax <- max(x); ymin <- min(y); ymax <- max(y)
  y_level <- ymin + levels / 100 * (ymax - ymin)
  required <- vapply(y_level, function(yy) {
    if (ceiling == "ce_fdh") {
      ok <- x[y >= yy - 1e-12 * max(1, abs(ymax - ymin))]
      if (!length(ok)) return(NA_real_)
      (min(ok) - xmin) / (xmax - xmin) * 100
    } else {
      if (!is.finite(cr$slope) || cr$slope <= 0) return(NA_real_)
      pct <- ((yy - cr$intercept) / cr$slope - xmin) / (xmax - xmin) * 100
      if (pct > 100) NA_real_ else max(0, pct)
    }
  }, numeric(1))
  data.frame(predictor = predictor, ceiling = ceiling,
             outcome_level = levels, required_percent = required,
             required_score = xmin + required / 100 * (xmax - xmin),
             stringsAsFactors = FALSE)
}

#' Necessary condition analysis on native construct scores
#'
#' Tests whether each predictor construct is necessary (but not necessarily
#' sufficient) for high levels of a target construct, following Dul (2016).
#' Ceiling lines are drawn on the fixed native construct scores: CE-FDH is the
#' non-decreasing step ceiling through the upper-left empty zone and CR-FDH is
#' the least-squares line through the CE-FDH corner points. The effect size
#' `d` is the ceiling zone divided by the observed scope; significance comes
#' from permuting the target scores. The bottleneck table reports, for each
#' outcome level (percent of the observed target scope), the minimum
#' predictor level (percent of its observed scope) required by the ceiling.
#' With `esse = TRUE`, the NCA-ESSE sensitivity extension of Becker, Richter,
#' Ringle and Sarstedt (2026) recomputes `d` after removing observations whose
#' joint empirical CDF `P(X <= x_i, Y >= y_i)` does not exceed each threshold,
#' against the joint-uniform benchmark `t * (1 - log(t))`.
#'
#' @param fit Converged native fit.
#' @param target Target (outcome) construct name.
#' @param predictors Predictor construct names; default is the direct
#'   structural predecessors of `target`.
#' @param ceiling Ceiling line(s): `"ce_fdh"` and/or `"cr_fdh"`.
#' @param R Permutation replications; `0` disables the permutation test.
#' @param seed Optional seed; the caller's RNG state is restored.
#' @param level Significance level is `1 - level` for the `necessary` flag
#'   (combined with the heuristic `d >= 0.1`).
#' @param steps Bottleneck outcome levels are `0, 100/steps, ..., 100` percent
#'   of the observed target scope.
#' @param esse Logical; add the NCA-ESSE sensitivity table.
#' @param esse_thresholds ECDF thresholds for ESSE, in `[0, 1)`.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @return A `plssem_nca` object: `$table` (one row per predictor and ceiling,
#'   unrounded), `$bottleneck`, `$esse` (or `NULL`), `$ceilings` (corner
#'   points / line coefficients and scope per predictor), `$cautions`, and
#'   `$settings`.
#' @details Scores are fixed at their estimated values: measurement and
#'   structural uncertainty are not propagated, and the permutation test is
#'   conditional on the scores. The scope is the observed score range, so `d`
#'   and bottleneck percentages are sensitive to extreme observations; ESSE
#'   probes that sensitivity. Necessity is not sufficiency and neither is
#'   causal identification. The `d` benchmarks (0.1/0.3/0.5) are descriptive
#'   heuristics from Dul (2016), not decision rules.
#' @references
#' Dul, J. (2016). Necessary condition analysis (NCA): Logic and methodology
#' of "necessary but not sufficient" causality. Organizational Research
#' Methods, 19(1), 10-52. doi:10.1177/1094428115584005
#'
#' Becker, J.-M., Richter, N. F., Ringle, C. M., & Sarstedt, M. (2026).
#' Must-have, or maybe not? A sensitivity-based extension to necessary
#' condition analysis. Journal of Business Research, 206, 115920.
#' @examples
#' # 1. Agronomic: is soil quality / leaf nutrition necessary for yield?
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
#'                  pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' nca <- pls_nca(fit, target = "YIELD", R = 99L, seed = 1L, esse = TRUE)
#' nca$table
#' head(nca$bottleneck, 12)
#' head(nca$esse)
#'
#' # 2. Known-truth diagnostic: yield capped by water availability.
#' set.seed(7)
#' water <- runif(300)
#' cap <- 2 + 8 * pmin(water, 0.6) / 0.6
#' sim <- data.frame(water = water, yield = cap - rexp(300, rate = 1.5))
#' ms <- pls_model(
#'   pls_measurement(pls_reflective("WATER", "water"),
#'                   pls_reflective("YIELD", "yield")),
#'   pls_structural(pls_path("WATER", "YIELD")))
#' nca_sim <- pls_nca(pls_fit(ms, sim, engine = "native"), "YIELD",
#'                    R = 99L, seed = 1L)
#' nca_sim$table  # large d: water is necessary for high yield
#' nca_sim$bottleneck
#'
#' # 3. Integration: should-have total effects beside must-have necessity.
#' pls_effects(fit)
#' nca_pt <- pls_nca(fit, target = "YIELD", predictors = "SOIL",
#'                   ceiling = "ce_fdh", R = 99L, seed = 1L, lang = "pt")
#' nca_pt$table
#' nca_pt$cautions
#' @export
pls_nca <- function(fit, target, predictors = NULL,
                    ceiling = c("ce_fdh", "cr_fdh"), R = 999L, seed = NULL,
                    level = 0.95, steps = 10L, esse = FALSE,
                    esse_thresholds = seq(0, 0.05, by = 0.005),
                    lang = c("en", "pt")) {
  lang <- match.arg(lang)
  .pls_nca_check_fit(fit, "pls_nca()")
  paths <- .pls_paths_df(fit$model)
  v <- .pls_nca_validate_args(fit, target, predictors, ceiling, R, seed, level,
                              steps, unique(paths$from[paths$to == target]))
  predictors <- v$predictors; ceiling <- v$ceiling; R <- v$R; steps <- v$steps
  if (!is.logical(esse) || length(esse) != 1L || is.na(esse))
    .pls_abort("esse must be TRUE or FALSE.")
  if (esse && (!is.numeric(esse_thresholds) || !length(esse_thresholds) ||
               any(!is.finite(esse_thresholds)) || any(esse_thresholds < 0) ||
               any(esse_thresholds >= 1)))
    .pls_abort("esse_thresholds must be finite numbers in [0, 1).")
  esse_thresholds <- sort(unique(esse_thresholds))
  scores <- fit$native$scores
  y <- scores[[target]]
  if (!is.numeric(y) || any(!is.finite(y)) || diff(range(y)) <= 0)
    .pls_abort("Target construct '", target, "' has constant or non-finite scores; ",
               "the NCA scope is undefined.")
  n <- length(y)
  tx <- function(en, pt) if (lang == "pt") pt else en

  fits <- list(); rows <- list(); bottlenecks <- list(); esses <- list()
  for (p in predictors) {
    x <- scores[[p]]
    if (!is.numeric(x) || any(!is.finite(x)) || diff(range(x)) <= 0)
      .pls_abort("Predictor construct '", p, "' has constant or non-finite scores; ",
                 "the NCA scope is undefined.")
    ce <- .pls_nca_ce(x, y); cr <- .pls_nca_cr(x, y, ce)
    fits[[p]] <- list(scope_x = range(x), scope_y = range(y),
                      ce_fdh = list(corner_x = ce$corner_x, corner_y = ce$corner_y),
                      cr_fdh = list(intercept = cr$intercept, slope = cr$slope))
    for (cl in ceiling) {
      obj <- if (cl == "ce_fdh") ce else cr
      rows[[length(rows) + 1L]] <- data.frame(
        predictor = p, ceiling = cl, d = obj$d,
        d_class = .pls_nca_class(obj$d), p_value = NA_real_,
        necessary = NA, accuracy_percent = obj$accuracy, R = R,
        stringsAsFactors = FALSE)
      bottlenecks[[length(bottlenecks) + 1L]] <-
        .pls_nca_bottleneck(x, y, p, cl, steps, cr)
      if (esse)
        esses[[length(esses) + 1L]] <- .pls_nca_esse(x, y, p, cl, esse_thresholds)
    }
  }
  table <- do.call(rbind, rows); rownames(table) <- NULL

  if (R > 0L) {
    st <- .pls_rng_save(); on.exit(.pls_rng_restore(st), add = TRUE)
    if (!is.null(seed)) set.seed(seed)
    counts <- integer(nrow(table))
    for (r in seq_len(R)) {
      yp <- sample(y)
      for (i in seq_len(nrow(table))) {
        if (!is.finite(table$d[i])) next
        dp <- .pls_nca_d(scores[[table$predictor[i]]], yp, table$ceiling[i])
        if (is.finite(dp) && dp >= table$d[i] - 1e-12) counts[i] <- counts[i] + 1L
      }
    }
    table$p_value <- ifelse(is.finite(table$d), (1 + counts) / (R + 1), NA_real_)
  }
  table$necessary <- ifelse(is.finite(table$d) & is.finite(table$p_value),
                            table$d >= 0.1 & table$p_value < 1 - level, NA)

  routes <- .pls_effect_routes(fit$native$paths, 10000L)
  ancestors <- unique(vapply(
    routes, function(r) if (r$to == target) r$from else NA_character_,
    character(1)))
  ancestors <- ancestors[!is.na(ancestors)]
  cautions <- c(
    tx("Necessity is not sufficiency and neither identifies causality: a necessary condition can be present while the outcome stays low.",
       "Necessidade n\u00e3o \u00e9 sufici\u00eancia e nenhuma das duas identifica causalidade: uma condi\u00e7\u00e3o necess\u00e1ria pode estar presente com o desfecho baixo."),
    tx("Scores are fixed at their estimated values; measurement uncertainty is not propagated and the permutation test is conditional on the scores.",
       "Os escores s\u00e3o fixos nos valores estimados; a incerteza de mensura\u00e7\u00e3o n\u00e3o \u00e9 propagada e o teste de permuta\u00e7\u00e3o \u00e9 condicional aos escores."),
    tx("The scope is the observed score range: d and bottleneck percentages are sensitive to extreme observations (see ESSE sensitivity).",
       "O escopo \u00e9 a amplitude observada dos escores: d e os percentuais de gargalo s\u00e3o sens\u00edveis a observa\u00e7\u00f5es extremas (veja a sensibilidade ESSE)."),
    tx("d benchmarks 0.1/0.3/0.5 and the d >= 0.1 necessity flag are descriptive heuristics, not decision rules.",
       "Os marcos 0,1/0,3/0,5 de d e o sinalizador d >= 0,1 s\u00e3o heur\u00edsticas descritivas, n\u00e3o regras de decis\u00e3o."),
    tx("Bottleneck percentages refer to the observed scope, not to a theoretical or agronomic scale.",
       "Os percentuais de gargalo referem-se ao escopo observado, n\u00e3o a uma escala te\u00f3rica ou agron\u00f4mica."))
  if (any(!predictors %in% ancestors))
    cautions <- c(cautions, tx(
      "At least one predictor has no directed structural path into the target; its necessity is not part of the structural model.",
      "Ao menos um preditor n\u00e3o tem caminho estrutural dirigido at\u00e9 o alvo; sua necessidade n\u00e3o faz parte do modelo estrutural."))
  if (any(!is.finite(table$d)))
    cautions <- c(cautions, tx(
      "CR-FDH is undefined when the ceiling has a single corner point (maximum outcome already at the minimum predictor score).",
      "CR-FDH \u00e9 indefinido quando o teto tem um \u00fanico ponto de canto (desfecho m\u00e1ximo j\u00e1 no escore m\u00ednimo do preditor)."))
  if (R == 0L)
    cautions <- c(cautions, tx(
      "Permutation test disabled (R = 0): p-values and necessity flags are unavailable.",
      "Teste de permuta\u00e7\u00e3o desativado (R = 0): valores-p e sinalizadores de necessidade indispon\u00edveis."))
  else if (R < 999L)
    cautions <- c(cautions, tx(
      "Few permutation replications; assess p-value stability before reporting.",
      "Poucas r\u00e9plicas de permuta\u00e7\u00e3o; avalie a estabilidade do valor-p antes de relatar."))
  if (n < 100L)
    cautions <- c(cautions, tx(
      "Fewer than 100 observations: ceiling zones are unstable; treat d as descriptive.",
      "Menos de 100 observa\u00e7\u00f5es: zonas de teto s\u00e3o inst\u00e1veis; trate d como descritivo."))

  structure(list(
    table = table,
    bottleneck = do.call(rbind, bottlenecks),
    esse = if (esse) do.call(rbind, esses) else NULL,
    ceilings = fits, target = target, predictors = predictors,
    cautions = cautions,
    settings = list(target = target, predictors = predictors, ceiling = ceiling,
                    R = R, seed = seed, level = level, steps = steps,
                    esse = esse,
                    esse_thresholds = if (esse) esse_thresholds else NULL,
                    lang = lang, engine = fit$engine, n_used = n,
                    permutation = if (R > 0L) "(1 + #(d* >= d)) / (R + 1)" else NULL)),
    class = "plssem_nca")
}

#' Print a necessary condition analysis
#'
#' @param x A `plssem_nca` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "YIELD")))
#' print(pls_nca(pls_fit(m, d, engine = "native"), "YIELD", R = 99L, seed = 1L))
#' @export
print.plssem_nca <- function(x, ...) {
  cat("<plsSEMflow necessary condition analysis>\n")
  cat("Target:", x$target, "| Predictors:", paste(x$predictors, collapse = ", "),
      "| n =", x$settings$n_used, "\n")
  print(x$table, row.names = FALSE)
  invisible(x)
}

.pls_cipma_bounds <- function(scale_min, scale_max, indicators) {
  resolve <- function(v, nm) {
    if (missing(v) || is.null(v) || !is.numeric(v) || !length(v) ||
        any(!is.finite(v)))
      .pls_abort(nm, " is required: declare the theoretical indicator bounds ",
                 "explicitly (one number for a common scale, or a named numeric ",
                 "vector per indicator). Empirical min/max bounds are not ",
                 "substituted silently.")
    if (length(v) == 1L && is.null(names(v)))
      return(stats::setNames(rep(v, length(indicators)), indicators))
    if (is.null(names(v)) || anyDuplicated(names(v)))
      .pls_abort(nm, " must be one number or a uniquely named numeric vector ",
                 "with one entry per indicator.")
    missing_ind <- setdiff(indicators, names(v))
    if (length(missing_ind))
      .pls_abort(nm, " has no bound for indicator(s): ",
                 paste(missing_ind, collapse = ", "),
                 ". Declare theoretical bounds for every indicator of the ",
                 "predictor and target constructs.")
    v[indicators]
  }
  lo <- resolve(scale_min, "scale_min"); hi <- resolve(scale_max, "scale_max")
  bad <- indicators[hi <= lo]
  if (length(bad))
    .pls_abort("scale_max must exceed scale_min for indicator(s): ",
               paste(bad, collapse = ", "), ".")
  list(min = lo, max = hi)
}

#' Combined importance-performance map analysis (cIPMA)
#'
#' Builds a native IPMA for a target construct and combines it with necessary
#' condition analysis, following Hauff, Richter, Sarstedt and Ringle (2024).
#' Importance is the total structural effect on the target (sum over all
#' directed routes of path products); performance rescales each indicator to
#' 0-100 with user-declared theoretical bounds and averages with normalized
#' outer weights. The unstandardized importance is the standardized total
#' effect rescaled by the ratio of rescaled-score standard deviations, so it
#' reads as target performance points per predictor performance point. NCA
#' (see [pls_nca()]) adds the must-have logic beside the IPMA should-have
#' logic: constructs are classified by above/below-mean unstandardized
#' importance and necessity.
#'
#' @param fit Converged native fit.
#' @param target Target (outcome) construct name.
#' @param predictors Predictor constructs with a directed path into `target`;
#'   default is all structural ancestors of `target`.
#' @param scale_min,scale_max Theoretical indicator bounds, required: one
#'   number each for a common scale (e.g. 1 and 7 for Likert items), or named
#'   numeric vectors with one entry per indicator of the predictor and target
#'   constructs. No empirical default is substituted.
#' @param ceiling Ceiling line(s) for the NCA part: `"ce_fdh"` and/or
#'   `"cr_fdh"`. Necessity uses the first ceiling listed.
#' @param R Permutation replications for the NCA part; `0` disables it.
#' @param seed Optional seed; the caller's RNG state is restored.
#' @param level Significance level is `1 - level` for the necessity flag.
#' @param steps Bottleneck outcome levels, as in [pls_nca()].
#' @param esse Logical; add the NCA-ESSE sensitivity table.
#' @param lang Language of cautions, `"en"` or `"pt"`.
#' @return A `plssem_cipma` object: `$table` (importance, performance, NCA
#'   effect sizes, necessity, priority; unrounded), `$bottleneck`, `$esse`,
#'   `$nca` (the full [pls_nca()] object), `$performance_detail` (per-indicator
#'   rescaling audit), `$cautions`, and `$settings`.
#' @details Performance is only as meaningful as the declared theoretical
#'   bounds; indicator means outside the bounds push performance outside
#'   0-100 and are flagged, never clipped. Negative outer weights make the
#'   0-100 rescaling hard to interpret and are flagged. The above/below-mean
#'   importance split is relative to the included predictors. The existing
#'   cSEM adapter [pls_ipma()] is unchanged; this is the native route.
#' @references
#' Hauff, S., Richter, N. F., Sarstedt, M., & Ringle, C. M. (2024). Importance
#' and performance in PLS-SEM and NCA: Introducing the combined
#' importance-performance map analysis (cIPMA). Journal of Retailing and
#' Consumer Services, 78, 103723. doi:10.1016/j.jretconser.2024.103723
#'
#' Dul, J. (2016). Necessary condition analysis (NCA): Logic and methodology
#' of "necessary but not sufficient" causality. Organizational Research
#' Methods, 19(1), 10-52. doi:10.1177/1094428115584005
#' @examples
#' # 1. Agronomic: declared theoretical bounds per indicator.
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("SOIL", "YIELD"),
#'                  pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' cip <- pls_cipma(fit, target = "YIELD",
#'   scale_min = c(soil_om = 0, soil_cec = 0, soil_whc = 0, leaf_n = 0,
#'                 leaf_p = 0, leaf_k = 0, grain_yield = 0, biomass = 0,
#'                 harvest_index = 0),
#'   scale_max = c(soil_om = 6, soil_cec = 30, soil_whc = 0.6, leaf_n = 50,
#'                 leaf_p = 6, leaf_k = 30, grain_yield = 10000,
#'                 biomass = 20000, harvest_index = 1),
#'   R = 99L, seed = 1L)
#' cip$table
#' head(cip$bottleneck, 12)
#'
#' # 2. Known-truth diagnostic: Likert-scale simulation, common 1-7 bounds.
#' set.seed(42); n <- 400
#' A <- rnorm(n); B <- 0.6 * A + rnorm(n, 0, 0.8)
#' C <- 0.5 * B + 0.3 * A + rnorm(n, 0, 0.8)
#' item <- function(z) pmin(7, pmax(1, round(4 + 1.2 * z + rnorm(n, 0, 0.7))))
#' sim <- data.frame(a1 = item(A), a2 = item(A), a3 = item(A),
#'                   b1 = item(B), b2 = item(B), b3 = item(B),
#'                   c1 = item(C), c2 = item(C), c3 = item(C))
#' ms <- pls_model(
#'   pls_measurement(pls_reflective("A", c("a1", "a2", "a3")),
#'                   pls_reflective("B", c("b1", "b2", "b3")),
#'                   pls_reflective("C", c("c1", "c2", "c3"))),
#'   pls_structural(pls_path("A", "B"), pls_path("A", "C"), pls_path("B", "C")))
#' cip_sim <- pls_cipma(pls_fit(ms, sim, engine = "native"), target = "C",
#'                      scale_min = 1, scale_max = 7, R = 99L, seed = 1L)
#' cip_sim$table
#'
#' # 3. Integration: structural interpretation beside cIPMA, in Portuguese.
#' pls_structural_interpret(fit)$effects
#' cip_pt <- pls_cipma(fit, target = "YIELD",
#'   scale_min = c(soil_om = 0, soil_cec = 0, soil_whc = 0, leaf_n = 0,
#'                 leaf_p = 0, leaf_k = 0, grain_yield = 0, biomass = 0,
#'                 harvest_index = 0),
#'   scale_max = c(soil_om = 6, soil_cec = 30, soil_whc = 0.6, leaf_n = 50,
#'                 leaf_p = 6, leaf_k = 30, grain_yield = 10000,
#'                 biomass = 20000, harvest_index = 1),
#'   R = 99L, seed = 1L, lang = "pt")
#' cip_pt$table
#' cip_pt$cautions
#' @export
pls_cipma <- function(fit, target, predictors = NULL, scale_min, scale_max,
                      ceiling = c("ce_fdh", "cr_fdh"), R = 999L, seed = NULL,
                      level = 0.95, steps = 10L, esse = FALSE,
                      lang = c("en", "pt")) {
  lang <- match.arg(lang)
  .pls_nca_check_fit(fit, "pls_cipma()")
  routes <- .pls_effect_routes(fit$native$paths, 10000L)
  cn <- .pls_construct_names(fit$model)
  ancestors <- cn[cn %in% unique(vapply(
    routes, function(r) if (r$to == target) r$from else NA_character_,
    character(1)))]
  v <- .pls_nca_validate_args(fit, target, predictors, ceiling, R, seed, level,
                              steps, ancestors)
  predictors <- v$predictors; ceiling <- v$ceiling; R <- v$R; steps <- v$steps
  not_ancestor <- setdiff(predictors, ancestors)
  if (length(not_ancestor))
    .pls_abort("cIPMA predictors need a directed structural path into the target ",
               "(importance is the total effect). No path into '", target,
               "' from: ", paste(not_ancestor, collapse = ", "), ".")
  constructs <- fit$model$measurement$constructs
  names(constructs) <- cn
  involved <- c(predictors, target)
  indicators <- unique(unlist(lapply(constructs[involved], `[[`, "indicators"),
                              use.names = FALSE))
  if (missing(scale_min) || missing(scale_max))
    .pls_abort("scale_min and scale_max are required: declare the theoretical ",
               "indicator bounds explicitly (one number each for a common ",
               "scale, or named numeric vectors per indicator). Empirical ",
               "min/max bounds are not substituted silently.")
  bounds <- .pls_cipma_bounds(scale_min, scale_max, indicators)
  tx <- function(en, pt) if (lang == "pt") pt else en

  data_used <- fit$native$data_used
  weights <- fit$native$weights
  performance <- stats::setNames(rep(NA_real_, length(involved)), involved)
  rescaled_sd <- performance
  detail_rows <- list(); negative_weight <- character()
  for (cst in involved) {
    inds <- constructs[[cst]]$indicators
    w <- weights$weight[match(paste(cst, inds),
                              paste(weights$construct, weights$indicator))]
    if (any(!is.finite(w)) || abs(sum(w)) <= .Machine$double.eps)
      .pls_abort("Outer weights for construct '", cst,
                 "' are non-finite or sum to zero; performance rescaling is undefined.")
    if (any(w < 0)) negative_weight <- c(negative_weight, cst)
    w_norm <- w / sum(w)
    x_rescaled <- sweep(sweep(as.matrix(data_used[, inds, drop = FALSE]),
                              2, bounds$min[inds], "-"),
                        2, bounds$max[inds] - bounds$min[inds], "/") * 100
    score_rescaled <- drop(x_rescaled %*% w_norm)
    performance[cst] <- mean(score_rescaled)
    rescaled_sd[cst] <- stats::sd(score_rescaled)
    detail_rows[[cst]] <- data.frame(
      construct = cst, indicator = inds, weight = w,
      weight_normalized = w_norm, scale_min = bounds$min[inds],
      scale_max = bounds$max[inds],
      indicator_mean = colMeans(data_used[, inds, drop = FALSE]),
      indicator_performance = colMeans(x_rescaled),
      stringsAsFactors = FALSE)
  }
  if (!is.finite(rescaled_sd[target]) || rescaled_sd[target] <= 0 ||
      any(!is.finite(rescaled_sd[predictors])) || any(rescaled_sd[predictors] <= 0))
    .pls_abort("Rescaled construct scores have zero variance; unstandardized ",
               "importance is undefined.")

  path_est <- fit$native$paths$estimate
  importance_std <- vapply(predictors, function(p) {
    rr <- Filter(function(r) r$from == p && r$to == target, routes)
    sum(vapply(rr, function(r) prod(path_est[r$edges]), numeric(1)))
  }, numeric(1))
  importance_unstd <- importance_std * rescaled_sd[target] / rescaled_sd[predictors]

  nca <- pls_nca(fit, target = target, predictors = predictors,
                 ceiling = ceiling, R = R, seed = seed, level = level,
                 steps = steps, esse = esse, lang = lang)
  d_of <- function(cl) {
    z <- nca$table$d[nca$table$ceiling == cl]
    names(z) <- nca$table$predictor[nca$table$ceiling == cl]
    unname(z[predictors])
  }
  primary <- nca$table[nca$table$ceiling == ceiling[1L], ]
  primary <- primary[match(predictors, primary$predictor), ]
  high <- unname(importance_unstd > mean(importance_unstd))
  necessary <- primary$necessary
  priority <- ifelse(is.na(necessary), NA_character_,
                     ifelse(high & necessary, "Top priority",
                            ifelse(!high & necessary, "Bottleneck risk",
                                   ifelse(high, "Important driver", "Low priority"))))
  table <- data.frame(
    predictor = predictors,
    importance_std = unname(importance_std),
    importance_unstd = unname(importance_unstd),
    performance = unname(performance[predictors]),
    target_performance = unname(performance[target]),
    d_ce_fdh = if ("ce_fdh" %in% ceiling) d_of("ce_fdh") else NA_real_,
    d_cr_fdh = if ("cr_fdh" %in% ceiling) d_of("cr_fdh") else NA_real_,
    p_value = primary$p_value, necessary = necessary,
    high_importance = high, priority = priority,
    stringsAsFactors = FALSE)
  rownames(table) <- NULL

  cautions <- c(
    tx("Should-have (IPMA importance/performance) and must-have (NCA necessity) are different logics; a top-priority construct needs both, and necessity alone does not imply a large average effect.",
       "Should-have (import\u00e2ncia/desempenho do IPMA) e must-have (necessidade do NCA) s\u00e3o l\u00f3gicas diferentes; um construto priorit\u00e1rio precisa das duas, e necessidade sozinha n\u00e3o implica efeito m\u00e9dio grande."),
    tx("Performance depends on the declared theoretical bounds; bounds chosen after seeing the data make performance circular.",
       "O desempenho depende dos limites te\u00f3ricos declarados; limites escolhidos ap\u00f3s ver os dados tornam o desempenho circular."),
    tx("The high/low importance split is the mean over the included predictors: relative, not an absolute threshold.",
       "A divis\u00e3o import\u00e2ncia alta/baixa \u00e9 a m\u00e9dia entre os preditores inclu\u00eddos: relativa, n\u00e3o um limiar absoluto."),
    nca$cautions)
  if (length(predictors) == 1L)
    cautions <- c(cautions, tx(
      "With a single predictor the mean split cannot flag high importance; interpret importance on its own scale.",
      "Com um \u00fanico preditor a divis\u00e3o pela m\u00e9dia n\u00e3o sinaliza import\u00e2ncia alta; interprete a import\u00e2ncia em sua pr\u00f3pria escala."))
  if (length(negative_weight))
    cautions <- c(cautions, tx(
      paste0("Negative outer weights in construct(s) ",
             paste(negative_weight, collapse = ", "),
             ": the 0-100 performance rescaling is hard to interpret."),
      paste0("Pesos externos negativos no(s) construto(s) ",
             paste(negative_weight, collapse = ", "),
             ": a reescala de desempenho 0-100 \u00e9 dif\u00edcil de interpretar.")))
  if (any(performance < 0 | performance > 100))
    cautions <- c(cautions, tx(
      "Performance outside 0-100: indicator means lie outside the declared theoretical bounds (flagged, not clipped).",
      "Desempenho fora de 0-100: m\u00e9dias dos indicadores fora dos limites te\u00f3ricos declarados (sinalizado, sem truncamento)."))

  structure(list(
    table = table, bottleneck = nca$bottleneck, esse = nca$esse, nca = nca,
    performance_detail = { pd <- do.call(rbind, detail_rows); rownames(pd) <- NULL; pd },
    target = target, predictors = predictors, cautions = cautions,
    settings = list(target = target, predictors = predictors,
                    scale_min = bounds$min, scale_max = bounds$max,
                    ceiling = ceiling, primary_ceiling = ceiling[1L],
                    R = R, seed = seed, level = level, steps = steps,
                    esse = esse, lang = lang, engine = fit$engine,
                    n_used = nrow(data_used))),
    class = "plssem_cipma")
}

#' Print a combined importance-performance map analysis
#'
#' @param x A `plssem_cipma` object.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "YIELD")))
#' print(pls_cipma(pls_fit(m, d, engine = "native"), "YIELD",
#'   scale_min = c(soil_om = 0, soil_cec = 0, soil_whc = 0, grain_yield = 0,
#'                 biomass = 0, harvest_index = 0),
#'   scale_max = c(soil_om = 6, soil_cec = 30, soil_whc = 0.6,
#'                 grain_yield = 10000, biomass = 20000, harvest_index = 1),
#'   R = 99L, seed = 1L))
#' @export
print.plssem_cipma <- function(x, ...) {
  cat("<plsSEMflow combined importance-performance map analysis (cIPMA)>\n")
  cat("Target:", x$target, "| Predictors:", paste(x$predictors, collapse = ", "),
      "| n =", x$settings$n_used, "\n")
  print(x$table, row.names = FALSE)
  invisible(x)
}
