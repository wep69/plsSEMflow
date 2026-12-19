test_that("inverse square root scenarios use prospective absolute effects", {
  z <- pls_sample_size(c(.2, .3, .5), 30)
  expect_equal(z$n_required_approx, c(155, 69, 25))
  expect_equal(z$shortfall_approx, c(125, 39, 0))
  expect_equal(z$n_independent, rep(30, 3))
  expect_true(all(z$alpha_directional == .05 & z$target_power == .8))
})
test_that("planning without independent count does not assert adequacy", {
  z <- pls_sample_size(.3)
  expect_true(is.na(z$n_independent))
  expect_true(is.na(z$shortfall_approx))
})
test_that("invalid planning inputs fail explicitly", {
  for (b in list(0, -0.3, NA_real_, Inf, numeric(), 1.1, "0.3", 1e-300, matrix(.3))) {
    expect_error(pls_sample_size(b), "beta_min|Effect too small")
  }
  for (n in list(0, NA_real_, Inf, 1.5, c(10, 20), "10", -1)) {
    expect_error(pls_sample_size(.3, n), "n_independent")
  }
})
