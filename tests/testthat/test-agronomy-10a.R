.agronomy_10a_env <- function() {
  f <- system.file("examples","agronomy_10A.R",package="plsSEMflow")
  expect_true(nzchar(f) && file.exists(f))
  e <- new.env(parent=globalenv()); sys.source(f,envir=e); e
}
test_that("simulated plot examples are reproducible and preserve RNG state", {
  e <- .agronomy_10a_env(); set.seed(951); before <- .Random.seed
  for(case in c("soil","physiology")) for(n in c(30L,120L)) {
    a <- e$agronomy_10a_data(case,n,1025L)
    expect_identical(a,e$agronomy_10a_data(case,n,1025L))
    expect_identical(.Random.seed,before)
    expect_equal(nrow(a$data),n)
    expect_equal(length(unique(a$data$plot_id)),n)
    expect_true(all(a$data$data_origin=="SIMULATED / SIMULADO"))
    expect_true(all(is.finite(as.matrix(a$data[,setdiff(names(a$data),c("plot_id","data_origin"))]))))
    expect_equal(length(a$model$measurement$constructs),4L)
  }
  expect_error(e$agronomy_10a_data("soil",n=10))
})
test_that("scientific specifications distinguish composite and reflective blocks", {
  e <- .agronomy_10a_env()
  soil <- e$agronomy_10a_data("soil")
  phys <- e$agronomy_10a_data("physiology")
  expect_identical(soil$model$measurement$constructs[[1]]$type,"composite")
  expect_identical(soil$model$measurement$constructs[[1]]$mode,"B")
  expect_true(all(vapply(phys$model$measurement$constructs,function(z) z$type=="reflective",logical(1))))
  expect_equal(nrow(pls_design_audit(soil$data,unit="plot_id")$data),120L)
})
test_that("soil pilot produces matching point and bootstrap table keys", {
  e <- .agronomy_10a_env()
  a <- e$agronomy_10a_run("soil",n=120L,R=29L,graphics=FALSE,influence=FALSE)
  expect_true(a$fit$native$converged)
  expect_equal(a$design$counts$n_units,120)
  expect_equal(a$boot$R,29L)
  expect_equal(a$tables$paths_point$estimate,a$tables$paths_bootstrap$estimate)
  expect_true(all(is.na(a$tables$paths_point$conf_low)))
  expect_true(any(grepl("SIMULADOS",attr(a$tables$effects_bootstrap,"publication_notes"))))
  expect_equal(nrow(a$prediction$assignments),240L)
  expect_true(is.null(a$jackknife))
})
test_that("physiology pilot uses independent plots and English labelling", {
  e <- .agronomy_10a_env()
  a <- e$agronomy_10a_run("physiology",n=120L,R=29L,lang="en",graphics=FALSE,influence=FALSE)
  expect_true(a$fit$native$converged)
  expect_equal(a$design$counts$n_units,120)
  expect_true(all(a$prediction$assignments$fold %in% 1:5))
  expect_true(any(grepl("SIMULATED DATA",attr(a$tables$effects_bootstrap,"publication_notes"))))
  expect_true(all(a$tables$paths_bootstrap$n_valid<=29))
})
test_that("small-N pilot retains all plots and exposes deletion sensitivity", {
  e <- .agronomy_10a_env()
  a <- e$agronomy_10a_run("physiology",n=30L,R=29L,graphics=FALSE,influence=TRUE)
  expect_equal(a$design$counts$n_units,30)
  expect_equal(a$jackknife$settings$n_units,30)
  expect_equal(nrow(a$jackknife$units),30L)
  expect_equal(nrow(a$prediction$assignments),60L)
  expect_true(all(a$planning$n_independent==30))
})
