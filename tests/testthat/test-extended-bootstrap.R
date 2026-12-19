.extended_boot_fixture <- function() {
  set.seed(701)
  n <- 96L; x <- rnorm(n); m <- .65*x+rnorm(n,sd=.5); y <- .3*x+.5*m+rnorm(n,sd=.5)
  d <- data.frame(x1=x+rnorm(n,sd=.1),x2=x+rnorm(n,sd=.1),
    m1=m+rnorm(n,sd=.1),m2=m+rnorm(n,sd=.1),y1=y+rnorm(n,sd=.1),y2=y+rnorm(n,sd=.1),g=rep(1:12,each=8))
  model <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),
    pls_reflective("M",c("m1","m2")),pls_reflective("Y",c("y1","y2"))),
    pls_structural(pls_mediation("X","M","Y",direct=TRUE)))
  pls_fit(model,d,engine="native")
}

test_that("extended bootstrap preserves primary draws and computes paired effects", {
  f <- .extended_boot_fixture()
  before <- .Random.seed
  b <- suppressWarnings(pls_bootstrap(f,R=39,seed=5,extended=TRUE))
  expect_identical(.Random.seed,before)
  legacy <- suppressWarnings(pls_bootstrap(f,R=39,seed=5))
  expect_equal(b$draws[,colnames(legacy$draws),drop=FALSE],legacy$draws)
  expect_true(all(c("HTMT","HTMT2","alpha","rhoC","AVE","R2","R2_adjusted","f2","specific_indirect","total_indirect","total") %in% b$table$component))
  D <- b$draws
  ind <- D[,"path::X -> M"]*D[,"path::M -> Y"]
  expect_equal(D[,"specific_indirect::X -> M -> Y"],ind)
  expect_equal(D[,"total_indirect::X -> Y"],ind)
  expect_equal(D[,"total::X -> Y"],ind+D[,"path::X -> Y"])
  expect_equal(unname(b$table$n_valid),unname(colSums(is.finite(D))))
  expect_equal(b$table$n_valid+b$table$n_failed,rep(b$R,nrow(b$table)))
  expect_equal(b$table$estimate[b$table$parameter=="R2::Y"],unname(f$native$r2["Y"]))
  expect_equal(nrow(b$replicate_diagnostics),39L)
  expect_true(all(b$replicate_diagnostics$n_distinct_units<=96))
})

test_that("extended guard suppresses insufficient intervals without replacing draws", {
  f <- .extended_boot_fixture()
  b <- suppressWarnings(pls_bootstrap(f,R=25,seed=9,extended=TRUE,min_valid=26))
  expect_true(all(is.na(b$table$conf_low)))
  expect_true(all(b$table$CI_status %in% c("insufficient_draws","undefined_reference")))
  expect_true(any(is.finite(b$draws)))
  expect_error(pls_bootstrap(f,min_valid_fraction=1.1),"min_valid_fraction")
  expect_error(pls_bootstrap(f,extended=TRUE,max_paths=1),"max_paths")
  e <- pls_structural_interpret(f,b)$effects
  expect_true(all(is.na(e$conf_low)))
})

test_that("cluster BCa records deletion units and failed refits", {
  f <- .extended_boot_fixture()
  b <- suppressWarnings(pls_bootstrap(f,R=29,seed=2,extended=TRUE,unit="cluster",cluster="g",interval="bca"))
  expect_equal(b$n_units,12L)
  expect_equal(nrow(b$jackknife_draws),12L)
  expect_equal(b$jackknife_diagnostics$n_removed,rep(8L,12))
  expect_equal(b$replicate_diagnostics$n_rows,rep(96L,29))
  bad <- plsSEMflow:::.pls_boot_capture(f,rep(1L,96))
  expect_null(bad$value)
  expect_identical(bad$stage,"refit")
  expect_true(nzchar(bad$error))
  expect_true(all(is.na(plsSEMflow:::.pls_bca_limits(.5,c(.3,.4,.6,.7),rep(.5,4),.95))))
})

test_that("extended diagnostics publication uses stored method and provenance", {
  f <- .extended_boot_fixture()
  b <- suppressWarnings(pls_bootstrap(f,R=39,seed=5,extended=TRUE,interval="basic"))
  t <- pls_publication_table(f,"bootstrap_diagnostics",boot=b,lang="pt")
  expect_equal(t$estimate,b$table$estimate)
  expect_equal(t$conf_low,b$table$conf_low)
  expect_true(all(t$CI_method=="basic"))
  expect_equal(attr(t,"publication_settings")$R,39L)
  expect_error(pls_publication_table(f,"bootstrap_diagnostics"),"extended")
  b$reference <- NULL
  expect_error(pls_publication_table(f,"bootstrap_diagnostics",boot=b),"provenance")
})

test_that("frozen BCa reference and degenerate alignment are handled", {
  # Independent Python fixture, using type-7 quantiles and ordinary delete-one acceleration.
  boot <- c(.12,.18,.23,.31,.34,.40,.44,.48,.53,.57,.65,.78)
  jack <- c(.25,.29,.31,.33,.36,.45)
  expect_equal(plsSEMflow:::.pls_bca_limits(.37,boot,jack,.80),
    c(0.142799311058696,0.557822944275292),tolerance=1e-10)
  f <- .extended_boot_fixture()$native
  z <- f; z$loadings$loading[z$loadings$construct=="X"] <- 0
  expect_error(plsSEMflow:::.pls_boot_signs(z,f),"sign alignment")
})
