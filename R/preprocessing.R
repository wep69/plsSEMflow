#' Audit indicator types, missingness and measurement scales
#'
#' No recoding, imputation, exclusion or inference about the missingness
#' mechanism is performed. Numeric ordinal indicators must be declared.
#' @param model A model created by `pls_model()`.
#' @param data Original data frame.
#' @param ordered Optional names of indicators measured on an ordinal scale.
#' @param cluster Optional declared independent-unit column.
#' @param lang Language of cautions, en or pt.
#' @return Indicator profiles, category counts, missingness patterns, row map,
#'   unit counts before and after complete-case selection, and cautions.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' audit <- pls_preprocess_audit(m, d)
#' audit$counts
#' audit_pt <- pls_preprocess_audit(m, d, lang = "pt")
#' audit_pt$cautions
#' @export
pls_preprocess_audit <- function(model, data, ordered = NULL, cluster = NULL,
                                 lang = c("en", "pt")) {
  lang <- match.arg(lang)
  .pls_validate_model(model)
  v <- .pls_manifest_names(model)
  if (!is.data.frame(data) || !nrow(data) || anyNA(names(data)) || anyDuplicated(names(data)) || !all(v %in% names(data)))
    .pls_abort("Data must contain all manifest columns, unique names and at least one row.")
  if (!is.null(ordered) && (!is.character(ordered) || anyNA(ordered) ||
      anyDuplicated(ordered) || !all(ordered %in% v)))
    .pls_abort("ordered must identify unique manifest indicators.")
  ordered <- unique(c(ordered, v[vapply(data[v], is.ordered, logical(1))]))
  unit <- .pls_uncertainty_units(data, cluster)
  if (!all(vapply(data[v], function(z) is.atomic(z) && !is.complex(z) && is.null(dim(z)), logical(1))))
    .pls_abort("Indicators must be scalar atomic columns.")
  miss <- is.na(data[v])
  infinite <- vapply(data[v], function(z) if((is.numeric(z) && !is.complex(z))) is.infinite(z) else rep(FALSE,length(z)), logical(nrow(data)))
  infinite <- matrix(infinite, nrow=nrow(data), dimnames=list(NULL,v))
  eligible <- rowSums(miss | infinite)==0L
  categories <- list()
  profiles <- lapply(v, function(nm) {
    z <- data[[nm]]
    type <- if(nm %in% ordered) "ordinal" else if(is.factor(z) || is.character(z) || is.logical(z)) "categorical" else if((is.numeric(z) && !is.complex(z))) "numeric" else "unsupported"
    finite <- if((is.numeric(z) && !is.complex(z))) z[is.finite(z)] else numeric()
    vals <- z[!is.na(z)]
    if((is.numeric(z) && !is.complex(z))) vals <- z[is.finite(z)]
    if(type %in% c("ordinal","categorical")) {
      tt <- table(if(is.factor(z)) factor(vals,levels=levels(z),ordered=is.ordered(z)) else vals)
      categories[[nm]] <<- data.frame(indicator=rep(nm,length(tt)),category=as.character(names(tt)),n=as.integer(tt),stringsAsFactors=FALSE)
    }
    data.frame(indicator=nm,type=type,n_missing=sum(is.na(z)),
      n_infinite=if((is.numeric(z) && !is.complex(z))) sum(is.infinite(z)) else 0L,
      n_observed=length(vals),n_distinct=length(unique(vals)),
      mean=if(type=="numeric" && length(finite)) mean(finite) else NA_real_,
      sd=if(type=="numeric" && length(finite)>1L) stats::sd(finite) else NA_real_,
      min=if(type=="numeric" && length(finite)) min(finite) else NA_real_,
      max=if(type=="numeric" && length(finite)) max(finite) else NA_real_,
      stringsAsFactors=FALSE)
  })
  tab <- do.call(rbind,profiles)
  pattern <- apply(miss,1L,function(z) paste(as.integer(z),collapse=""))
  counts <- table(pattern)
  tx <- function(en,pt) if(lang=="pt") pt else en
  cautions <- tx("Missingness patterns do not identify MCAR, MAR or MNAR. Complete-case selection may change the target population.","Padr\u00f5es de aus\u00eancia n\u00e3o identificam MCAR, MAR ou MNAR. A sele\u00e7\u00e3o de casos completos pode alterar a popula\u00e7\u00e3o-alvo.")
  if(any(tab$n_infinite>0)) cautions <- c(cautions,tx("Infinite values must be resolved explicitly; they are not missing values.","Valores infinitos exigem resolu\u00e7\u00e3o expl\u00edcita; n\u00e3o s\u00e3o dados ausentes."))
  if(any(tab$type!="numeric")) cautions <- c(cautions,tx("Do not convert categories to integer scores implicitly. Declare ordinal scales and justify the estimator.","N\u00e3o converta categorias implicitamente em escores inteiros. Declare escalas ordinais e justifique o estimador."))
  if(any(tab$n_distinct<2L)) cautions <- c(cautions,tx("At least one indicator has fewer than two observed values.","Pelo menos um indicador tem menos de dois valores observados."))
  if(any(vapply(categories,function(z) any(z$n<5L),logical(1)))) cautions <- c(cautions,tx("Sparse or empty categories: inspect thresholds and correlation stability; five is a descriptive flag only.","Categorias raras ou vazias: avalie limiares e estabilidade das correla\u00e7\u00f5es; cinco \u00e9 apenas um alerta descritivo."))
  if(length(unique(unit[eligible]))<100L) cautions <- c(cautions,tx("Few retained units; assess power and selection sensitivity. This is not a sample-size rule.","Poucas unidades retidas; avalie pot\u00eancia e sensibilidade \u00e0 sele\u00e7\u00e3o. N\u00e3o \u00e9 regra de tamanho amostral."))
  structure(list(indicators=tab,categories=categories,
    patterns=data.frame(pattern=names(counts),n=as.integer(counts)),pattern_order=v,
    row_map=data.frame(row=seq_len(nrow(data)),unit=unit,n_missing=rowSums(miss),n_infinite=rowSums(infinite),complete_finite=eligible),
    counts=data.frame(n_rows=nrow(data),n_complete=sum(eligible),n_units=length(unique(unit)),n_units_retained=length(unique(unit[eligible])),n_units_fully_retained=sum(vapply(split(eligible,unit),all,logical(1)))),
    cautions=cautions,settings=list(ordered=ordered,cluster=cluster,lang=lang)),class="plssem_preprocessing_audit")
}

#' Prepare an explicit training and assessment split without leakage
#'
#' Continuous data only. Returns unscaled retained rows for fitting and
#' diagnostic standardized matrices calculated using training statistics only.
#' No imputation or automatic category conversion. Complete-case metrics are
#' conditional on retained rows. The caller must justify the split design.
#' @param model A model created by `pls_model()`.
#' @param data Original data frame.
#' @param train,test Disjoint integer row indices, defined before preprocessing.
#' @param cluster Optional declared independent-unit column; checked before deletion.
#' @param na_action Fail on missing values (default) or explicitly use complete cases.
#' @param lang Language of cautions, en or pt.
#' @param ordered Optional declared ordinal indicators; refused by this continuous-only split.
#' @return Raw split data, training center/scale, diagnostic standardized matrices,
#'   retained and omitted original row indices, and separate audits.
#' @examples
#' d <- pls_data("soil_crop")
#' m <- pls_model(
#'   pls_measurement(
#'     pls_reflective("SOIL", c("soil_om", "soil_cec", "soil_whc")),
#'     pls_reflective("NUTR", c("leaf_n", "leaf_p", "leaf_k")),
#'     pls_reflective("YIELD", c("grain_yield", "biomass", "harvest_index"))),
#'   pls_structural(pls_path("SOIL", "NUTR"), pls_path("NUTR", "YIELD")))
#' set.seed(1L)
#' train <- sample(nrow(d), 270L)
#' split <- pls_preprocess_split(m, d, train = train,
#'                               test = setdiff(seq_len(nrow(d)), train),
#'                               lang = "pt")
#' split$cautions
#' dim(split$train_z)
#' @export
pls_preprocess_split <- function(model, data, train, test, cluster = NULL,
                                 na_action = c("fail", "complete"), lang = c("en", "pt"), ordered = NULL) {
  na_action <- match.arg(na_action); lang <- match.arg(lang)
  .pls_validate_model(model,data)
  valid_index <- function(i) is.numeric(i) && length(i)>0L && all(is.finite(i)) &&
    all(i==floor(i)) && all(i>=1 & i<=nrow(data)) && !anyDuplicated(i)
  if(!valid_index(train) || !valid_index(test) || length(intersect(train,test)))
    .pls_abort("train and test must be nonempty disjoint unique integer row indices.")
  u <- .pls_uncertainty_units(data,cluster)
  if(length(intersect(u[train],u[test]))) .pls_abort("Training and assessment units overlap before preprocessing.")
  v <- .pls_manifest_names(model)
  if(length(ordered)) .pls_abort("Continuous split does not accept declared ordinal indicators.")
  .pls_check_numeric(data,v)
  at <- pls_preprocess_audit(model,data[train,,drop=FALSE],cluster=cluster,lang=lang)
  ae <- pls_preprocess_audit(model,data[test,,drop=FALSE],cluster=cluster,lang=lang)
  if(any(at$indicators$n_infinite>0L) || any(ae$indicators$n_infinite>0L))
    .pls_abort("Infinite indicator values must be resolved before preprocessing.")
  kt <- at$row_map$complete_finite; ke <- ae$row_map$complete_finite
  if(na_action=="fail" && (any(!kt) || any(!ke))) .pls_abort("Missing values detected; choose an explicit strategy.")
  if(sum(kt)<3L || sum(ke)<1L) .pls_abort("Need at least three retained training rows and one assessment row.")
  dt <- data[train[kt],,drop=FALSE]; de <- data[test[ke],,drop=FALSE]
  sc <- .pls_standardize(dt[v])
  ze <- sweep(sweep(as.matrix(de[v]),2L,sc$center,"-"),2L,sc$scale,"/")
  if(any(!is.finite(ze))) .pls_abort("Nonfinite assessment values after training-based scaling.")
  if(any(!kt) || any(!ke)) .pls_warn("Complete-case split: inspect omitted rows and units; evaluation is conditional on retained data.")
  structure(list(train=dt,test=de,center=sc$center,scale=sc$scale,
    train_z=sc$z,test_z=ze,rows=list(train_used=train[kt],train_omitted=train[!kt],test_used=test[ke],test_omitted=test[!ke]),
    audits=list(train=at,test=ae),settings=list(cluster=cluster,na_action=na_action,lang=lang),
    cautions=if(lang=="pt") "Use os dados brutos retidos no ajuste. A escala foi estimada somente no treino; n\u00e3o garante independ\u00eancia ou aus\u00eancia de vi\u00e9s de sele\u00e7\u00e3o." else "Fit retained raw data. Scaling is estimated only on training data; independence and absence of selection bias are not guaranteed."),class="plssem_preprocessing_split")
}
