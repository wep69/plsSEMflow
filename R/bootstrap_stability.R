# Monte Carlo precision of stored bootstrap draws, not sampling uncertainty.
.pls_mc_rank_band <- function(x, p, mc_level) {
  x <- sort(x[is.finite(x)]); m <- length(x)
  if (!m) return(c(NA_real_, NA_real_))
  a <- (1-mc_level)/2
  lo <- stats::qbinom(a, m, p)
  hi <- stats::qbinom(1-a, m, p)+1
  # Missing limits indicate that a finite order statistic cannot bound this tail.
  c(if (lo >= 1) x[lo] else NA_real_, if (hi <= m) x[hi] else NA_real_)
}

#' Diagnose bootstrap interval stability and Monte Carlo precision
#'
#' Assesses how bootstrap interval endpoints stabilize across replication checkpoints and quantifies their Monte Carlo precision.
#'
#' @param boot Native bootstrap object from pls_bootstrap().
#' @param checkpoints Increasing or unordered integer numbers of attempted draws;
#'   NULL uses 999, 4999, 9999 when available, and the full run.
#' @param methods Interval methods to compare on the same draws. NULL uses
#'   percentile, basic and, when stored jackknife draws exist, BCa.
#' @param component Optional vector of parameter families to retain.
#' @param mc_level Confidence level for marginal Monte Carlo order-statistic bands.
#' @param tolerance Optional positive absolute endpoint difference, specified in
#'   parameter units before inspecting results. NULL does not classify stability.
#' @param lang Language of cautions, pt or en.
#' @return List with checkpoint table, pairwise method comparison at the largest
#'   checkpoint, metadata and cautions. The original object is unchanged.
#' @details Prefixes are nested and not independent replications. The largest
#'   checkpoint is only a numerical reference, not a true confidence interval.
#'   For percentile and basic endpoints, marginal order-statistic bands quantify
#'   Monte Carlo uncertainty conditional on the observed data and finite draws,
#'   assuming independent bootstrap draws and a continuous bootstrap distribution
#'   (ties can make the rank bands conservative). Missing outer ranks yield NA.
#'   Bands target population quantiles, not the sampling uncertainty of the
#'   parameter; they are not simultaneous. For BCa the adjusted probabilities
#'   depend on the draws, so these bands are deliberately not reported.
#'   Validity guards are inherited. Older objects must be regenerated if their
#'   guard metadata or jackknife draws are absent. No method is selected by
#'   narrowness, significance, or apparent stability. No new resampling is done.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' boot <- pls_bootstrap(fit, R = 99L, seed = 1L)
#' stab <- pls_boot_stability(boot, lang = "pt")
#' head(stab$table)
#' stab$cautions
#' @export
pls_boot_stability <- function(boot, checkpoints = NULL, methods = NULL,
                               component = NULL, mc_level = .95,
                               tolerance = NULL, lang = c("pt", "en")) {
  lang <- match.arg(lang)
  if (!inherits(boot,"plssem_bootstrap") || !identical(boot$engine,"native"))
    .pls_abort("A native plssem_bootstrap object is required.")
  d <- boot$draws; t <- boot$table
  if (!is.matrix(d) || !is.numeric(d) || !is.data.frame(t) ||
      !all(c("parameter","component","estimate") %in% names(t)) ||
      is.null(colnames(d)) || anyDuplicated(colnames(d)) ||
      anyDuplicated(t$parameter) || !setequal(t$parameter,colnames(d)) ||
      !identical(as.numeric(nrow(d)),as.numeric(boot$R)))
    .pls_abort("Invalid or inconsistent bootstrap draw metadata.")
  if (!is.numeric(boot$min_valid) || length(boot$min_valid)!=1L ||
      !is.finite(boot$min_valid) || boot$min_valid<2 || boot$min_valid!=floor(boot$min_valid) ||
      !is.numeric(boot$min_valid_fraction) || length(boot$min_valid_fraction)!=1L ||
      !is.finite(boot$min_valid_fraction) || boot$min_valid_fraction<0 || boot$min_valid_fraction>1 ||
      !is.numeric(boot$level) || length(boot$level)!=1L || !is.finite(boot$level) ||
      boot$level<=0 || boot$level>=1)
    .pls_abort("Regenerate the bootstrap object with valid guard and level metadata.")
  if (!is.numeric(mc_level) || length(mc_level)!=1L || !is.finite(mc_level) || mc_level<=0 || mc_level>=1)
    .pls_abort("mc_level must be between zero and one.")
  if (!is.null(tolerance) && (!is.numeric(tolerance) || length(tolerance)!=1L || !is.finite(tolerance) || tolerance<=0))
    .pls_abort("tolerance must be a positive finite absolute difference.")
  if (is.null(checkpoints)) checkpoints <- unique(c(c(999L,4999L,9999L)[c(999L,4999L,9999L)<=nrow(d)],nrow(d)))
  if (!is.numeric(checkpoints) || !length(checkpoints) || any(!is.finite(checkpoints)) ||
      any(checkpoints!=floor(checkpoints) | checkpoints<2 | checkpoints>nrow(d)))
    .pls_abort("checkpoints must be integers from 2 through the stored number of draws.")
  checkpoints <- sort(unique(as.integer(checkpoints)))
  jack <- boot$jackknife_draws
  has_jack <- is.matrix(jack) && is.numeric(jack) && nrow(jack)>=3L &&
    !is.null(colnames(jack)) && !anyDuplicated(colnames(jack)) && setequal(colnames(jack),colnames(d))
  if (is.null(methods)) methods <- c("percentile","basic",if(has_jack) "bca")
  if (!is.character(methods) || !length(methods) || anyNA(methods) ||
      any(!methods %in% c("percentile","basic","bca"))) .pls_abort("Unknown interval methods.")
  methods <- unique(methods)
  if ("bca" %in% methods && !has_jack) .pls_abort("BCa comparison requires stored jackknife draws; rerun bootstrap with interval='bca'.")
  if (!is.null(component)) {
    if (!is.character(component) || !length(component) || anyNA(component) || any(!component %in% t$component))
      .pls_abort("Unknown bootstrap component.")
    t <- t[t$component %in% component,,drop=FALSE]
  }
  a <- (1-boot$level)/2
  records <- vector("list",nrow(t)*length(checkpoints)*length(methods)); k <- 0L
  for (j in seq_len(nrow(t))) {
    key <- t$parameter[j]; theta <- t$estimate[j]
    for (b in checkpoints) {
      x <- d[seq_len(b),key]; x <- x[is.finite(x)]; m <- length(x)
      allowed <- is.finite(theta) && m>=boot$min_valid && m/b>=boot$min_valid_fraction
      q <- if (allowed) .pls_quantile(x,c(a,1-a)) else c(NA_real_,NA_real_)
      lband <- if (allowed) .pls_mc_rank_band(x,a,mc_level) else rep(NA_real_,2)
      hband <- if (allowed) .pls_mc_rank_band(x,1-a,mc_level) else rep(NA_real_,2)
      for (method in methods) {
        ci <- rep(NA_real_,2); lb <- hb <- ci
        if (allowed) {
          if (method=="percentile") {ci <- q; lb <- lband; hb <- hband}
          if (method=="basic") {ci <- 2*theta-rev(q); lb <- 2*theta-rev(hband); hb <- 2*theta-rev(lband)}
          if (method=="bca") ci <- .pls_bca_limits(theta,x,jack[,key],boot$level)
        }
        available <- all(is.finite(ci))
        status <- if (!is.finite(theta)) "undefined_reference" else if (!allowed) "insufficient_draws" else if (!available) "undefined_interval" else "available"
        k <- k+1L
        records[[k]] <- data.frame(parameter=key,component=t$component[j],method=method,
          R=b,n_valid=m,valid_fraction=m/b,estimate=theta,conf_low=ci[1],conf_high=ci[2],
          width=if(available) diff(ci) else NA_real_,
          mc_low_lower=lb[1],mc_low_upper=lb[2],mc_high_lower=hb[1],mc_high_upper=hb[2],
          mc_tail_probability_se=if(allowed && method!="bca") sqrt(a*(1-a)/m) else NA_real_,
          expected_tail_draws=if(method!="bca") m*a else NA_real_,
          CI_status=status,stringsAsFactors=FALSE)
      }
    }
  }
  tab <- do.call(rbind,records); rownames(tab) <- NULL
  last <- tab[tab$R==max(checkpoints),,drop=FALSE]
  # Match via integer parameter/method indices, avoiding arbitrary text separators.
  key_index <- match(tab$parameter,t$parameter)+(match(tab$method,methods)-1L)*nrow(t)
  last_index <- match(last$parameter,t$parameter)+(match(last$method,methods)-1L)*nrow(t)
  ref <- last[match(key_index,last_index),,drop=FALSE]
  tab$delta_low <- tab$conf_low-ref$conf_low; tab$delta_high <- tab$conf_high-ref$conf_high
  tab$max_endpoint_change <- pmax(abs(tab$delta_low),abs(tab$delta_high))
  tab$within_tolerance <- NA
  if (!is.null(tolerance)) {
    eligible <- tab$R<max(checkpoints) & is.finite(tab$max_endpoint_change)
    tab$within_tolerance[eligible] <- tab$max_endpoint_change[eligible]<=tolerance
  }
  # Method comparisons are descriptive, evaluated on exactly the same prefix.
  comparisons <- list(); h <- 0L
  if (length(methods)>1L) for (pair in utils::combn(methods,2L,simplify=FALSE)) {
    aa <- last[last$method==pair[1],,drop=FALSE]; bb <- last[last$method==pair[2],,drop=FALSE]
    bb <- bb[match(aa$parameter,bb$parameter),,drop=FALSE]
    h <- h+1L
    comparisons[[h]] <- data.frame(parameter=aa$parameter,component=aa$component,R=aa$R,
      method_a=pair[1],method_b=pair[2],delta_low=bb$conf_low-aa$conf_low,
      delta_high=bb$conf_high-aa$conf_high,delta_width=bb$width-aa$width,stringsAsFactors=FALSE)
  }
  comparison <- if (length(comparisons)) do.call(rbind,comparisons) else data.frame(parameter=character(),component=character(),R=integer(),method_a=character(),method_b=character(),delta_low=numeric(),delta_high=numeric(),delta_width=numeric())
  cautions <- if (lang=="pt") c("Prefixos dependentes: repetir com sementes independentes para avaliar estabilidade entre execu\u00e7\u00f5es.",
    "Bandas Monte Carlo marginais condicionais aos dados e \u00e0s r\u00e9plicas finitas; n\u00e3o s\u00e3o intervalos para o par\u00e2metro.",
    "BCa n\u00e3o recebe bandas de ordem porque suas probabilidades ajustadas s\u00e3o estimadas.",
    "Mais r\u00e9plicas n\u00e3o aumentam o n\u00famero de unidades independentes nem garantem cobertura.") else c(
    "Nested prefixes are dependent; repeat with independent seeds to assess between-run stability.",
    "Marginal Monte Carlo bands are conditional on data and finite draws, not parameter intervals.",
    "BCa has no rank bands because its adjusted probabilities are estimated.",
    "More draws do not increase independent units or guarantee coverage.")
  if (!is.null(boot$n_units) && length(boot$n_units)==1L && is.finite(boot$n_units) && boot$n_units<20L)
    cautions <- c(cautions,if(lang=="pt") "Poucas unidades independentes: avaliar influ\u00eancia, delineamento e cobertura por simula\u00e7\u00e3o; 20 \u00e9 apenas um alerta operacional." else "Few independent units: assess influence, design and coverage by simulation; 20 is only an operational alert.")
  if (identical(boot$unit,"cluster")) cautions <- c(cautions,if(lang=="pt") "Reamostragem por conglomerado exige unidades independentes e intercambi\u00e1veis; BCa por conglomerado \u00e9 experimental." else "Cluster bootstrap requires independent exchangeable units; cluster BCa is experimental.")
  if (any(tab$valid_fraction<1)) cautions <- c(cautions,if(lang=="pt") "Falhas podem induzir vi\u00e9s condicional; as bandas n\u00e3o corrigem a sele\u00e7\u00e3o de r\u00e9plicas finitas." else "Failures can induce conditional bias; bands do not correct selection of finite draws.")
  list(table=tab,comparison=comparison,metadata=list(checkpoints=checkpoints,methods=methods,
    level=boot$level,mc_level=mc_level,tolerance=tolerance,unit=boot$unit,n_units=boot$n_units,
    seed=boot$seed,min_valid=boot$min_valid,min_valid_fraction=boot$min_valid_fraction),cautions=cautions)
}
