.agronomy_10c_env <- function() {
  f <- system.file("examples","agronomy_10C.R",package="plsSEMflow")
  expect_true(nzchar(f)&&file.exists(f))
  e <- new.env(parent=globalenv()); sys.source(f,envir=e); e
}
test_that("conditional agronomy generator is reproducible and retains independent plots", {
  e <- .agronomy_10c_env(); set.seed(41); before <- .Random.seed
  for(scenario in c("moderation","quadratic")) for(n in c(30L,120L)) {
    a <- e$agronomy_10c_data(scenario,n)
    expect_identical(a,e$agronomy_10c_data(scenario,n))
    expect_identical(.Random.seed,before)
    expect_equal(nrow(a$data),n); expect_equal(length(unique(a$data$plot_id)),n)
    expect_true(all(a$data$data_origin=="SIMULATED / SIMULADO"))
    expect_equal(length(a$model$measurement$constructs),4L)
    expect_true(all(is.finite(as.matrix(a$data[,4:ncol(a$data)]))))
  }
  expect_error(e$agronomy_10c_data(n=19))
})
test_that("scenarios isolate the generator interaction and curvature", {
  e <- .agronomy_10c_env(); a <- e$agronomy_10c_data("moderation",30); b <- e$agronomy_10c_data("quadratic",30)
  expect_identical(a$model,b$model)
  keep <- setdiff(names(a$data),c("scenario","grain_yield","biomass","ear_mass"))
  expect_identical(a$data[keep],b$data[keep])
  expect_equal(c(a$truth$interaction,a$truth$quadratic),c(.35,0))
  expect_equal(c(b$truth$interaction,b$truth$quadratic),c(0,-.25))
})
test_that("joint score path products recover exact algebra and paired replicates", {
  e <- .agronomy_10c_env(); set.seed(81); n <- 80L
  x <- rnorm(n); z <- rnorm(n); m <- .60*x+.25*z+rnorm(n)
  y <- .20*x+.55*m+.25*z+.35*m*z
  s <- data.frame(SUPPLY=x,WATER=z,NUTRITION=m,PERFORMANCE=y)
  # Use estimated a; the mediator contains independent noise.
  a <- unname(coef(lm(NUTRITION~SUPPLY+WATER,data=s))["SUPPLY"])
  zs <- c(-.5,0,.5); before <- .Random.seed
  p <- e$agronomy_10c_product(s,zs,R=49L)
  expect_identical(.Random.seed,before)
  expect_equal(p$table$estimate,a*(.55+.35*zs),tolerance=1e-10)
  expect_equal(p$index$estimate,a*.35,tolerance=1e-10)
  d <- p$draws[complete.cases(p$draws),,drop=FALSE]
  ref <- d[,1]*(d[,3]+.5*d[,4]); expect_equal(p$table$boot_se[3],sd(ref))
  expect_equal(unname(c(p$table$conf_low[3],p$table$conf_high[3])),unname(quantile(ref,c(.025,.975))))
  q <- e$agronomy_10c_product(s,zs,R=0L)
  expect_equal(p$table$estimate,q$table$estimate); expect_true(all(is.na(q$table$conf_low)))
  expect_true(all(is.na(e$agronomy_10c_product(s,zs,R=5L)$table$conf_low)))
})
test_that("moderation pilot separates the baseline and fixed-score product", {
  e <- .agronomy_10c_env(); a <- e$agronomy_10c_run("moderation",120L,R=29L,graphics=FALSE,influence=FALSE,lang="en")
  expect_equal(a$design$counts$n_units,120); expect_equal(nrow(a$prediction$assignments),240L)
  expect_equal(a$tables$paths_point$estimate,a$tables$paths_bootstrap$estimate)
  expect_equal(a$conditional_product$table$estimate,a$conditional_product_point$table$estimate)
  b <- a$conditional$coefficients
  expect_equal(unname(a$conditional_product$coefficients["interaction"]),b$estimate[b$term=="xz"])
  expect_true(any(grepl("Linear baseline",attr(a$tables$effects_bootstrap,"publication_notes"))))
  expect_true(any(grepl("fixed scores",attr(a$tables$conditional_indirect_bootstrap,"publication_notes"))))
})
test_that("quadratic small-N pilot retains controls and derivative identity", {
  e <- .agronomy_10c_env(); a <- e$agronomy_10c_run("quadratic",30L,R=29L,graphics=FALSE,influence=TRUE)
  expect_null(a$conditional_product); expect_equal(a$jackknife$settings$n_units,30)
  expect_true(all(a$planning$n_independent==30)); expect_equal(a$conditional$settings$controls,c("SUPPLY","WATER"))
  b <- setNames(a$conditional$coefficients$estimate,a$conditional$coefficients$term)
  expect_equal(a$conditional$slopes$estimate,unname(b["x"])+2*unname(b["x2"])*a$conditional$slopes$x)
  expect_equal(a$conditional$curve$estimate,a$conditional_point$curve$estimate)
})
