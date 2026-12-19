# Experimental-design diagnostics. IDs are local to the supplied data frame.
.pls_design_columns <- function(data, cols, role, optional = TRUE) {
  if (is.null(cols) && optional) return(character())
  if (!is.character(cols) || !length(cols) || anyNA(cols) ||
      any(!nzchar(cols)) || anyDuplicated(cols) || !all(cols %in% names(data)))
    .pls_abort(role, " must name unique existing columns.")
  cols
}

.pls_design_key <- function(data, cols) {
  codes <- lapply(data[cols], function(x) {
    if (!is.atomic(x) || !is.null(dim(x)) || is.complex(x) || anyNA(x) ||
        any(!nzchar(trimws(as.character(x)))) ||
        (is.numeric(x) && any(!is.finite(x))))
      .pls_abort("Design keys require complete, finite, nonempty atomic identifiers.")
    match(x, unique(x))
  })
  key <- do.call(paste, c(unname(codes), sep="/"))
  match(key, unique(key))
}

#' Audit experimental units and declared dependence before PLS-SEM
#'
#' Counts observations, experimental units, blocks and declared resampling
#' groups separately. Compound identifiers are supported; independence is not
#' inferred from the data. No rows are removed or averaged.
#' @param data Nonempty data frame with unique column names.
#' @param unit Column names jointly identifying the experimental unit for the
#'   scientific effect of interest (e.g. block and plot).
#' @param cluster Optional column names jointly identifying a coarser declared
#'   resampling group, containing entire units; defaults to unit.
#' @param block Optional block identifier columns, for descriptive reporting.
#' @param treatment Optional treatment assignment columns, for reporting.
#' @param occasion Optional repeated-measure or subsample identifier columns.
#' @param lang Language for cautions, English or Portuguese.
#' @return List with augmented data, row map, unit sizes, replication counts,
#'   duplicate occasion rows, settings and cautions. Generated keys are local to
#'   these data; construct them before splitting into training/test sets.
#' @details Use the chosen grouping only after justifying the exchangeability
#'   of groups, randomization and prediction target. For split plots, the unit
#'   depends on the treatment or effect; a single grouping cannot reproduce all
#'   randomization levels. Grouped bootstrap does not fit a multilevel SEM or
#'   distinguish within-unit and between-unit relations. Grouping by blocks is
#'   not automatically appropriate for randomized complete block designs.
#' @references Hurlbert (1984), \doi{10.2307/1942661};
#'   Roberts et al. (2017), \doi{10.1111/ecog.02881}.
#' @examples
#' d <- pls_data("soil_crop")
#' audit <- pls_design_audit(d, unit = "id", treatment = "system")
#' audit$counts
#' audit_pt <- pls_design_audit(d, unit = "id", treatment = "system", lang = "pt")
#' audit_pt$cautions
#' @export
pls_design_audit <- function(data, unit, cluster = NULL, block = NULL,
                             treatment = NULL, occasion = NULL, lang = c("en", "pt")) {
  lang <- match.arg(lang)
  if (!is.data.frame(data) || !nrow(data) || anyNA(names(data)) ||
      any(!nzchar(names(data))) || anyDuplicated(names(data)))
    .pls_abort("data must be a nonempty data frame with unique column names.")
  reserved <- c(".pls_unit", ".pls_cluster", ".pls_n_rows")
  if (any(reserved %in% names(data))) .pls_abort("Reserved design column already present.")
  unit <- .pls_design_columns(data, unit, "unit", FALSE)
  cluster <- .pls_design_columns(data, cluster, "cluster")
  block <- .pls_design_columns(data, block, "block")
  treatment <- .pls_design_columns(data, treatment, "treatment")
  occasion <- .pls_design_columns(data, occasion, "occasion")
  if (any(treatment %in% c("n_rows", "n_units", "n_groups")))
    .pls_abort("Treatment column name conflicts with replication-count columns.")
  if (!length(cluster)) cluster <- unit
  if (length(intersect(occasion, unit)) || length(intersect(occasion, cluster)))
    .pls_abort("occasion must not overlap unit or cluster columns.")
  u <- .pls_design_key(data, unit)
  g <- .pls_design_key(data, cluster)
  by_unit <- split(seq_len(nrow(data)), factor(u, levels=seq_len(max(u))))
  n_group <- vapply(by_unit, function(i) length(unique(g[i])), integer(1))
  if (any(n_group != 1L)) .pls_abort("Each experimental unit must belong to one declared resampling group.")
  first <- vapply(by_unit, function(i) i[1L], integer(1))
  sizes <- data.frame(.pls_unit=seq_len(max(u)), .pls_cluster=g[first],
                      .pls_n_rows=lengths(by_unit), row.names=NULL)
  b <- if(length(block)) .pls_design_key(data,block) else NULL
  t <- if(length(treatment)) .pls_design_key(data,treatment) else NULL
  varying_block <- if(length(b)) unname(which(vapply(by_unit,function(i) length(unique(b[i]))>1L,logical(1)))) else integer()
  varying_treatment <- if(length(t)) unname(which(vapply(by_unit,function(i) length(unique(t[i]))>1L,logical(1)))) else integer()
  duplicate_occasion <- integer()
  if (length(occasion)) {
    o <- .pls_design_key(data, unique(c(unit,occasion)))
    duplicate_occasion <- which(duplicated(o) | duplicated(o, fromLast=TRUE))
  }
  replication <- NULL
  if (length(t)) {
    t_groups <- split(seq_len(nrow(data)),factor(t,levels=seq_len(max(t))))
    tf <- vapply(t_groups,function(i) i[1L],integer(1))
    replication <- data[treatment][tf,,drop=FALSE]
    # Counts are descriptive: in crossover designs an individual can appear
    # in multiple treatment rows, and groups can span treatments.
    replication$n_rows <- lengths(t_groups)
    replication$n_units <- vapply(t_groups,function(i) length(unique(u[i])),integer(1))
    replication$n_groups <- vapply(t_groups,function(i) length(unique(g[i])),integer(1))
    rownames(replication) <- NULL
  }
  tr_design <- function(en,pt) if(lang=="pt") pt else en
  cautions <- tr_design("Independence and exchangeability of declared groups are not established by IDs. Justify randomization, shared environments and prediction target.",
                        "IDs n\u00e3o comprovam independ\u00eancia ou permutabilidade dos grupos. Justifique casualiza\u00e7\u00e3o, ambientes compartilhados e alvo de predi\u00e7\u00e3o.")
  if(any(sizes$.pls_n_rows>1L)) cautions <- c(cautions,tr_design("Multiple rows per unit: row-level bootstrap or random row folds risk pseudoreplication. Grouped inference does not separate within- and between-unit effects.","M\u00faltiplas linhas por unidade: bootstrap ou parti\u00e7\u00f5es por linha podem causar pseudorrepeti\u00e7\u00e3o. Agrupamento n\u00e3o separa efeitos intra e entre unidades."))
  if(max(g)<20L) cautions <- c(cautions,tr_design("Fewer than 20 declared groups: investigate small-sample bias and coverage; this is a descriptive warning, not a minimum sample-size rule.","Menos de 20 grupos declarados: investigue vi\u00e9s e cobertura em amostras pequenas. Alerta descritivo, n\u00e3o regra de tamanho m\u00ednimo."))
  if(length(varying_block)) cautions <- c(cautions,tr_design("Some units span blocks; inspect the crossed or incorrectly coded structure.","Algumas unidades atravessam blocos; confira estrutura cruzada ou codifica\u00e7\u00e3o."))
  if(length(varying_treatment)) cautions <- c(cautions,tr_design("Treatment varies within units; distinguish crossover, repeated treatment and coding errors. A single unit count does not define all treatment replications.","Tratamento varia dentro das unidades; distinga tratamentos repetidos, delineamento cruzado e erros de codifica\u00e7\u00e3o. Uma contagem n\u00e3o define todas as repeti\u00e7\u00f5es."))
  if(length(duplicate_occasion)) cautions <- c(cautions,tr_design("Repeated unit-occasion keys: distinguish technical subsamples from duplicated records before aggregation.","Chaves unidade-ocasi\u00e3o repetidas: distinga subamostras t\u00e9cnicas de registros duplicados antes da agrega\u00e7\u00e3o."))
  if(!is.null(replication) && any(replication$n_units<2L)) cautions <- c(cautions,tr_design("At least one treatment has fewer than two observed units; verify replication at the assignment level.","Pelo menos um tratamento tem menos de duas unidades observadas; verifique repeti\u00e7\u00e3o no n\u00edvel de aplica\u00e7\u00e3o."))
  if(!is.null(replication) && any(replication$n_groups<2L)) cautions <- c(cautions,tr_design("At least one treatment occurs in only one declared group; group-level generalization is not established.","Pelo menos um tratamento ocorre em somente um grupo declarado; generaliza\u00e7\u00e3o entre grupos n\u00e3o estabelecida."))
  augmented <- data
  augmented$.pls_unit <- u; augmented$.pls_cluster <- g
  structure(list(data=augmented, row_map=data.frame(row=seq_len(nrow(data)), .pls_unit=u,.pls_cluster=g),
                 unit_sizes=sizes, counts=data.frame(n_rows=nrow(data),n_units=max(u),n_groups=max(g),
                   n_blocks=if(length(b)) max(b) else NA_integer_,min_rows_per_unit=min(sizes$.pls_n_rows),
                   max_rows_per_unit=max(sizes$.pls_n_rows)), replication=replication,
                 varying_block_units=varying_block,varying_treatment_units=varying_treatment,
                 duplicate_occasion_rows=duplicate_occasion,cautions=cautions,
                 settings=list(unit=unit,cluster=cluster,block=block,treatment=treatment,occasion=occasion,lang=lang)),
            class="plssem_design")
}

#' Explicitly aggregate continuous indicators to experimental-unit means
#'
#' Changes the estimand to between-unit associations of arithmetic means.
#' Only use for a scientifically justified common observation window and
#' comparable within-unit sampling. No automatic missing-value removal.
#' @param design Result of `pls_design_audit()`.
#' @param variables Unique names of finite numeric continuous indicators.
#' @param acknowledge Must be TRUE to acknowledge the change of estimand.
#' @return Data frame with one row per unit, original constant design columns,
#'   local grouping keys, counts and arithmetic indicator means. Audit settings
#'   and cautions are stored in an attribute.
#' @details Time-varying treatments and blocks and duplicated declared occasion
#'   keys are rejected. Equal weights per observation within unit and per unit
#'   in subsequent fitting are not suitable for every sampling design. Does not
#'   adjust for blocks, estimate longitudinal effects or validate independence.
#' @examples
#' d <- pls_data("soil_crop")
#' # Two repeated occasions per experimental unit:
#' d2 <- d[rep(seq_len(60), each = 2), ]
#' d2$occasion <- rep(1:2, 60)
#' design <- pls_design_audit(d2, unit = "id", treatment = "system",
#'                            occasion = "occasion")
#' agg <- pls_aggregate_units(design,
#'                            variables = c("soil_om", "leaf_n", "grain_yield"),
#'                            acknowledge = TRUE)
#' head(agg)
#' @export
pls_aggregate_units <- function(design, variables, acknowledge = FALSE) {
  if (!inherits(design,"plssem_design")) .pls_abort("Expected a pls_design_audit result.")
  if (!identical(acknowledge,TRUE)) .pls_abort("Set acknowledge=TRUE only if unit means define the scientific estimand.")
  d <- design$data
  variables <- .pls_design_columns(d,variables,"variables",FALSE)
  settings <- design$settings
  keep <- unique(c(settings$unit,settings$cluster,settings$block,settings$treatment,".pls_unit",".pls_cluster"))
  if(length(intersect(variables,c(keep,settings$occasion,".pls_n_rows"))))
    .pls_abort("Do not average design identifiers or occasion columns.")
  if(length(design$varying_treatment_units) || length(design$varying_block_units))
    .pls_abort("Cannot average units spanning treatment or block assignments.")
  if(length(design$duplicate_occasion_rows)) .pls_abort("Resolve duplicated unit-occasion keys before aggregation.")
  if(!all(vapply(d[variables],function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x)),logical(1))))
    .pls_abort("Unit means require complete finite numeric indicators; no implicit omission or imputation.")
  units <- split(seq_len(nrow(d)),factor(d$.pls_unit,levels=design$unit_sizes$.pls_unit))
  first <- vapply(units,function(i) i[1L],integer(1))
  out <- d[first,keep,drop=FALSE]
  out$.pls_n_rows <- lengths(units)
  for(v in variables) out[[v]] <- vapply(units,function(i) mean(d[[v]][i]),numeric(1))
  rownames(out) <- NULL
  attr(out,"pls_design_aggregation") <- list(settings=settings, method="arithmetic unit mean",cautions=design$cautions)
  out
}
