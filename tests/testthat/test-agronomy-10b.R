.agronomy_10b_env <- function() {
  f <- system.file("examples","agronomy_10B.R",package="plsSEMflow")
  expect_true(nzchar(f) && file.exists(f))
  e <- new.env(parent=globalenv()); sys.source(f,envir=e); e
}
test_that("soil-health generator is reproducible and restores RNG", {
  e <- .agronomy_10b_env(); set.seed(2026); rng <- .Random.seed
  for(n in c(30L,120L)) {
    a <- e$agronomy_10b_data(n)
    expect_identical(a,e$agronomy_10b_data(n))
    expect_identical(.Random.seed,rng)
    expect_equal(nrow(a$data),2*n)
    expect_equal(length(unique(a$data$plot_id)),2*n)
    expect_equal(as.integer(table(a$data$management)),rep(n,2))
    expect_true(all(a$data$data_origin=="SIMULATED / SIMULADO"))
    expect_equal(length(a$model$measurement$constructs),5L)
    expect_identical(a$model$measurement$constructs[[1]]$mode,"B")
  }
  expect_error(e$agronomy_10b_data(19))
})
test_that("measurement sensitivity changes just the declared indicator values", {
  e <- .agronomy_10b_env(); a <- e$agronomy_10b_data(30L)
  b <- e$agronomy_10b_data(30L,scenario="changed_measurement")
  expect_identical(a$model,b$model)
  keep <- setdiff(names(a$data),c("beta_glucosidase","scenario"))
  expect_identical(a$data[keep],b$data[keep])
  expect_identical(a$data$beta_glucosidase[1:30],b$data$beta_glucosidase[1:30])
  expect_true(any(a$data$beta_glucosidase[31:60]!=b$data$beta_glucosidase[31:60]))
  expect_equal(b$truth$beta_glucosidase_loading,c(1,.35))
  expect_equal(a$truth$biomass_to_enzyme,b$truth$biomass_to_enzyme)
})
test_that("independent groups retain separate plot identifiers", {
  e <- .agronomy_10b_env(); a <- e$agronomy_10b_data(30L)
  d <- pls_design_audit(a$data,unit="plot_id",treatment="management")
  expect_equal(d$counts$n_units,60)
  expect_equal(d$replication$n_units,c(30,30))
  expect_length(intersect(d$data$.pls_cluster[d$data$management=="A"],d$data$.pls_cluster[d$data$management=="B"]),0)
})
test_that("group pilot reports exploratory aligned differences and group results", {
  e <- .agronomy_10b_env()
  a <- e$agronomy_10b_run(120L,R=29L,graphics=FALSE,influence=FALSE,lang="en")
  expect_identical(a$invariance$status,"not_tested")
  expect_identical(a$mga$groups,c("A","B"))
  expect_equal(unname(a$mga$settings$n_units),c(120,120))
  expect_equal(a$tables$mga_point$difference,a$tables$mga_exploratory$estimate1-a$tables$mga_exploratory$estimate2)
  expect_false(any(grepl("^p(_|$)",names(a$tables$mga_exploratory))))
  expect_true(all(a$tables$mga_exploratory$n_valid<=29))
  expect_true(any(grepl("not established",attr(a$tables$mga_point,"publication_notes"))))
  for(k in c("A","B")) {
    expect_equal(a$tables[[paste0(k,"_paths_point")]]$estimate,a$tables[[paste0(k,"_paths_bootstrap")]]$estimate)
    expect_equal(nrow(a$groups[[k]]$prediction$assignments),240L)
  }
})
test_that("small-N group pilot keeps measurement change and planning explicit", {
  e <- .agronomy_10b_env()
  a <- e$agronomy_10b_run(30L,R=29L,scenario="changed_measurement",graphics=FALSE,influence=TRUE)
  expect_true(a$invariance$simulated_loading_change)
  expect_equal(a$design$counts$n_units,60)
  expect_true(all(a$planning$n_independent==30))
  expect_true(all(vapply(a$groups,function(g) g$jackknife$settings$n_units==30,logical(1))))
})
