#' Conditional score associations and nonlinear sensitivity
#'
#' Exploratory regression on fixed scores of a converged native linear fit.
#' The fitted score measurement model is not re-estimated in the bootstrap.
#' This is not latent-interaction PLS or PLSc inference. Main effects are retained.
#' @param fit Converged native fit of the main-effects model.
#' @param predictor,outcome Names of predictor and outcome constructs.
#' @param moderator Optional continuous moderator construct. NULL fits a polynomial.
#' @param degree Polynomial degree (2 or 3) when moderator is NULL.
#' @param controls Additional construct names held at their sample means.
#' @param x_values Optional numeric predictor grid within observed range.
#' @param z_values Optional moderator values within observed range.
#' @param R Number of fixed-score bootstrap draws; zero disables intervals.
#' @param seed Optional random seed.
#' @param level Marginal percentile interval level.
#' @param cluster Optional independent-unit column in the analysis data.
#' @param lang Language of interpretive text, pt or en.
#' @return List of coefficient estimates, conditional curves and derivatives,
#'   support flags, bootstrap status, settings and cautions. Curve intervals
#'   describe conditional means, not prediction intervals. No causal inference.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' fit <- pls_fit(m, d, engine = "native")
#' cond <- pls_conditional_interpret(fit, predictor = "SOIL", outcome = "YIELD")
#' head(cond$curve)
#' cond_pt <- pls_conditional_interpret(fit, predictor = "NUTR",
#'                                      outcome = "YIELD", moderator = "SOIL",
#'                                      lang = "pt")
#' cond_pt$cautions
#' @export
pls_conditional_interpret <- function(fit, predictor, outcome, moderator = NULL,
    degree = 2L, controls = character(), x_values = NULL, z_values = NULL,
    R = 0L, seed = NULL, level = 0.95, cluster = NULL, lang = c("en", "pt")) {
  .pls_check_fit(fit); lang <- match.arg(lang)
  tr_conditional <- function(en, pt) if (lang == "pt") pt else en
  if (!identical(fit$engine,"native") || !isTRUE(fit$native$converged))
    .pls_abort("Conditional interpretation requires a converged native fit.")
  S <- fit$native$scores; n <- nrow(S); d <- fit$native$data_used
  scalar_name <- function(x) is.character(x) && length(x)==1L && !is.na(x) && nzchar(x)
  if (!scalar_name(predictor) || !scalar_name(outcome) || (!is.null(moderator) && !scalar_name(moderator)) || !is.character(controls))
    .pls_abort("Supply valid construct names.")
  roles <- c(predictor,outcome,moderator,controls)
  if (anyNA(roles) || anyDuplicated(roles) || !all(roles %in% names(S))) .pls_abort("Construct roles must be distinct and present in the fit.")
  if (!all(vapply(S[roles],function(x) is.numeric(x) && all(is.finite(x)),logical(1)))) .pls_abort("Scores must be finite numeric values.")
  if (!is.numeric(R) || length(R)!=1L || !is.finite(R) || R<0 || R>.Machine$integer.max || R!=floor(R)) .pls_abort("R must be a nonnegative integer.")
  if (!is.numeric(level) || length(level)!=1L || !is.finite(level) || level<=0 || level>=1) .pls_abort("level must be between zero and one.")
  if (is.null(moderator) && (!is.numeric(degree) || length(degree)!=1L || !degree %in% c(2,3))) .pls_abort("degree must be 2 or 3.")
  if (is.null(moderator) && !is.null(z_values)) .pls_abort("z_values requires a moderator.")
  x <- S[[predictor]]; y <- S[[outcome]]; z <- if (!is.null(moderator)) S[[moderator]] else NULL
  if (is.null(x_values)) x_values <- seq(min(x),max(x),length.out=41L)
  grid_ok <- function(v,a) is.numeric(v) && length(v)>0L && all(is.finite(v)) && all(v>=min(a) & v<=max(a))
  if (!grid_ok(x_values,x)) .pls_abort("x_values must be finite and within the observed predictor range.")
  if (!is.null(z)) {
    if (is.null(z_values)) z_values <- unique(as.numeric(stats::quantile(z,c(.25,.5,.75))))
    if (!grid_ok(z_values,z)) .pls_abort("z_values must be finite and within the observed moderator range.")
  }
  ctrl <- if(length(controls)) as.matrix(S[,controls,drop=FALSE]) else matrix(numeric(),n,0L)
  design <- function(x,z,ctrl) {
    A <- if(is.null(z)) cbind(1,x,x^2) else cbind(1,x,z,x*z)
    colnames(A) <- if(is.null(z)) c("intercept","x","x2") else c("intercept","x","z","xz")
    if(is.null(z) && degree==3L) A <- cbind(A,x3=x^3)
    if(length(controls)) { colnames(ctrl) <- paste0("control:",controls); A <- cbind(A,ctrl) }
    A
  }
  A <- design(x,z,ctrl); p <- ncol(A)
  estimate <- function(i) {
    B <- A[i,,drop=FALSE]; yy <- y[i]
    if(nrow(B)<=p) return(rep(NA_real_,p))
    f <- stats::lm.fit(B,yy)
    if(f$rank<p || any(!is.finite(f$coefficients))) return(rep(NA_real_,p))
    unname(f$coefficients)
  }
  b <- estimate(seq_len(n)); if(anyNA(b)) .pls_abort("Rank deficiency or insufficient residual degrees of freedom.")
  grid <- if(is.null(z)) data.frame(x=x_values) else expand.grid(x=x_values,z=z_values,KEEP.OUT.ATTRS=FALSE)
  G <- design(grid$x,grid$z,matrix(rep(colMeans(ctrl),each=nrow(grid)),nrow(grid),length(controls)))
  D <- G*0; D[,"x"] <- 1
  if(is.null(z)) { D[,"x2"] <- 2*grid$x; if(degree==3L) D[,"x3"] <- 3*grid$x^2 } else D[,"xz"] <- grid$z
  grid$within_joint_support <- TRUE
  if(!is.null(z)) {
    # Convex hull is only a geometric support screen, not a density guarantee.
    h <- grDevices::chull(x,z); h <- c(h,h[1]); cross <- vapply(seq_len(length(h)-1L),function(j) {
      a <- h[j]; k <- h[j+1L]; (x[k]-x[a])*(grid$z-z[a])-(z[k]-z[a])*(grid$x-x[a])
    },numeric(nrow(grid)))
    cross <- matrix(cross,nrow=nrow(grid)); tol <- sqrt(.Machine$double.eps)*max(1,abs(cross))
    grid$within_joint_support <- apply(cross,1,function(v) all(v>=-tol)||all(v<=tol))
  }
  if(is.null(cluster)) groups <- as.list(seq_len(n)) else {
    if(!scalar_name(cluster) || !cluster %in% names(d)) .pls_abort("cluster must name an analysis-data column.")
    g <- d[[cluster]]; if(!is.atomic(g) || !is.null(dim(g)) || anyNA(g) || any(!nzchar(as.character(g)))) .pls_abort("Invalid cluster identifiers.")
    groups <- split(seq_len(n),as.character(g))
  }
  units <- length(groups); if(R>0 && units<3L) .pls_abort("At least three resampling units are required.")
  state <- .pls_rng_save(); on.exit(.pls_rng_restore(state),add=TRUE)
  if(!is.null(seed)) set.seed(seed)
  draws <- matrix(NA_real_,R,p,dimnames=list(NULL,colnames(A)))
  for(i in seq_len(R)) {
    idx <- unlist(groups[sample.int(units,units,replace=TRUE)],use.names=FALSE)
    draws[i,] <- tryCatch(estimate(idx),error=function(e) rep(NA_real_,p))
  }
  valid <- stats::complete.cases(draws); nv <- sum(valid)
  draws_ok <- draws[valid,,drop=FALSE]
  summarize <- function(M) {
    est <- drop(M%*%b); B <- draws_ok%*%t(M)
    ci <- matrix(NA_real_,nrow(M),2L)
    if(R>0 && nv>=20L && nv/R>=.90) ci <- t(vapply(seq_len(nrow(M)),function(j) .pls_quantile(B[,j],c((1-level)/2,(1+level)/2)),numeric(2)))
    data.frame(estimate=est,boot_se=if(nv>=2L) apply(B,2,stats::sd) else rep(NA_real_,nrow(M)),conf_low=ci[,1],conf_high=ci[,2],n_valid=nv,
      interpretation=vapply(seq_along(est),function(j) if(!all(is.finite(ci[j,]))) tr_conditional("Interval unavailable.","Intervalo indispon\u00edvel.") else if(ci[j,1]>0 || ci[j,2]<0) tr_conditional("Marginal interval excludes zero.","Intervalo marginal exclui zero.") else tr_conditional("Interval includes zero; not evidence of absence.","Intervalo inclui zero; n\u00e3o comprova aus\u00eancia."),character(1)))
  }
  coef <- cbind(term=colnames(A),summarize(diag(p)))
  curve <- cbind(grid,summarize(G)); slopes <- cbind(grid,summarize(D))
  cautions <- c(tr_conditional("Fixed scores; measurement uncertainty is excluded.","Escores fixos; incerteza da medi\u00e7\u00e3o n\u00e3o incorporada."),
    tr_conditional("Associations only; no causal interpretation or latent interaction inference.","Apenas associa\u00e7\u00f5es; sem infer\u00eancia causal ou de intera\u00e7\u00e3o latente."),
    tr_conditional("Pointwise percentile intervals are not simultaneous or prediction intervals.","Intervalos percentis pontuais n\u00e3o s\u00e3o simult\u00e2neos nem de predi\u00e7\u00e3o."),
    tr_conditional("Joint convex-hull support is not evidence of dense local data; inspect observed scores.","O suporte geom\u00e9trico conjunto n\u00e3o garante densidade local; examine os escores observados."))
  if(units<100L) cautions <- c(cautions,tr_conditional("Small-unit alert: assess power and stability; not a universal minimum.","Alerta de poucas unidades: avalie pot\u00eancia e estabilidade; n\u00e3o \u00e9 m\u00ednimo universal."))
  if(is.null(cluster)) cautions <- c(cautions,tr_conditional("Row independence not verified.","Independ\u00eancia das linhas n\u00e3o verificada."))
  if(R>0 && (nv<20L || nv/R<.90)) cautions <- c(cautions,tr_conditional("Intervals suppressed due to insufficient valid draws.","Intervalos omitidos por insufici\u00eancia de r\u00e9plicas v\u00e1lidas."))
  list(coefficients=coef,curve=curve,slopes=slopes,draws=draws,
    bootstrap=data.frame(R=R,n_valid=nv,n_failed=R-nv),cautions=cautions,
    settings=list(predictor=predictor,outcome=outcome,moderator=moderator,degree=if(is.null(z)) degree else NULL,controls=controls,control_means=colMeans(ctrl),cluster=cluster,n_units=units,n_rows=n,level=level,seed=seed,lang=lang,method="fixed-score regression"))
}
