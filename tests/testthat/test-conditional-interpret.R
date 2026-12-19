.conditional_fixture <- function() {
  set.seed(318)
  d <- data.frame(x=rnorm(60),z=rnorm(60),g=rep(1:30,each=2))
  d$y <- .4*d$x+.2*d$z+.5*d$x*d$z+rnorm(60,sd=.3)
  m <- pls_model(pls_measurement(pls_composite("X","x",mode="A"),
    pls_composite("Z","z",mode="A"),pls_composite("Y","y",mode="A")),
    pls_structural(pls_path("X","Y"),pls_path("Z","Y")))
  pls_fit(m,d,engine="native")
}

test_that("conditional slopes and curves agree with direct regression", {
  f <- .conditional_fixture(); s <- f$native$scores
  b <- unname(coef(lm(Y~X*Z,s)))
  a <- pls_conditional_interpret(f,"X","Y",moderator="Z",x_values=c(0,.5),z_values=c(-.5,.5))
  expect_equal(a$coefficients$estimate,b)
  expect_equal(a$slopes$estimate,b[2]+b[4]*a$slopes$z)
  expect_equal(a$curve$estimate,b[1]+b[2]*a$curve$x+b[3]*a$curve$z+b[4]*a$curve$x*a$curve$z)
  expect_true(all(is.na(a$slopes$conf_low)))
  expect_error(pls_conditional_interpret(f,"X","Y",moderator="X"),"distinct")
  expect_error(pls_conditional_interpret(f,"X","Y",x_values=100),"observed")
})

test_that("polynomial derivative preserves lower-order terms and controls", {
  f <- .conditional_fixture(); s <- f$native$scores
  b <- unname(coef(lm(Y~X+I(X^2)+I(X^3)+Z,s)))
  a <- pls_conditional_interpret(f,"X","Y",controls="Z",degree=3L,x_values=c(-.5,0,.5))
  expect_equal(a$coefficients$estimate,b)
  expect_equal(a$slopes$estimate,b[2]+2*b[3]*a$slopes$x+3*b[4]*a$slopes$x^2)
  expect_equal(a$curve$estimate,b[1]+b[2]*a$curve$x+b[3]*a$curve$x^2+b[4]*a$curve$x^3+b[5]*mean(s$Z))
})

test_that("conditional cluster bootstrap is paired, reproducible and guarded", {
  f <- .conditional_fixture(); state <- .Random.seed
  a <- pls_conditional_interpret(f,"X","Y",moderator="Z",R=99L,seed=4,cluster="g",x_values=0,z_values=0)
  expect_identical(.Random.seed,state)
  expect_equal(a$settings$n_units,30L)
  expect_equal(a$slopes$conf_low,unname(quantile(a$draws[,"x"],.025,na.rm=TRUE)))
  expect_equal(a$bootstrap$n_valid+a$bootstrap$n_failed,99L)
  b <- pls_conditional_interpret(f,"X","Y",R=10L,seed=4)
  expect_true(all(is.na(b$curve$conf_low)))
  expect_error(pls_conditional_interpret(f,"X","Y",cluster="missing"),"cluster")
})

test_that("grouped prediction has no unit overlap and pools Q2 errors", {
  f <- .conditional_fixture(); p <- pls_predict(f,folds=5L,repeats=2L,seed=11,cluster="g")
  expect_true(all(vapply(split(p$assignments$fold,list(p$assignments$rep,p$assignments$unit)),function(x) length(unique(x))==1L,logical(1))))
  expect_equal(p$summary$Q2_score,1-sum(p$folds$SSE)/sum(p$folds$SSE_mean))
  expect_equal(p$summary$pooled_RMSE,sqrt(sum(p$folds$SSE)/sum(p$folds$n_test)))
  expect_equal(sum(p$folds$n_test),120L)
  expect_error(pls_predict(f,folds=31L,cluster="g"),"folds")
})
