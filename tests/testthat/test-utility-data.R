# Tests for the PBC pool, Weibull target and simulated data generator.

test_that("prepare_pbc_pool returns cleaned PBC covariates", {
  expect_named(pbc_pool, c("data", "cov_raw"))
  expect_equal(nrow(pbc_pool$data), 312)
  expect_false(anyNA(pbc_pool$data[, c("age", "bili", "albumin")]))
  expect_true(max(pbc_pool$data$age) < 120)
  expect_equal(pbc_pool$data$log_bili, log(pbc_pool$data$bili))
  expect_equal(colnames(pbc_pool$cov_raw), c("age", "log_bili", "albumin"))
})

test_that("weibull_AH equals the hazard for the exponential case", {
  # Shape 1: F(tau) / RMST(tau) = lambda for every tau.
  for (scale in c(0.5, 2, 10)) {
    expect_equal(weibull_AH(scale, 1, tau = 7), 1 / scale, tolerance = 1e-7)
  }
})

test_that("weibull_AH matches a direct calculation for shape 2", {
  scale <- 4
  F_tau <- 1 - exp(-(7 / scale)^2)
  R_tau <- integrate(function(u) exp(-(u / scale)^2), 0, 7)$value
  expect_equal(weibull_AH(scale, 2, 7), F_tau / R_tau, tolerance = 1e-7)
})

test_that("solve_weibull_scale inverts weibull_AH", {
  expect_equal(solve_weibull_scale(0.25, 1, 7), 4)
  for (eta in c(0.05, 0.3, 1.5)) {
    s <- solve_weibull_scale(eta, 2, 7)
    expect_equal(weibull_AH(s, 2, 7), eta, tolerance = 1e-6)
  }
  expect_true(is.na(solve_weibull_scale(0, 2, 7)))
  expect_true(is.na(solve_weibull_scale(-1, 2, 7)))
  expect_true(is.na(solve_weibull_scale(Inf, 2, 7)))
})

test_that("gen_data_uno returns consistent structure for every censoring type", {
  for (cens in c("none", "independent", "group_specific", "covariate_dependent")) {
    set.seed(10)
    dat <- gen_data_uno(200, beta_true, tau, pbc_pool, shape = 2, censoring = cens)

    expect_equal(dim(dat$Z), c(200, 4))
    expect_equal(colnames(dat$Z), names(beta_true))
    expect_true(all(dat$Z[, "Intercept"] == 1))
    expect_length(dat$X, 200)
    expect_true(all(dat$X <= tau))
    expect_true(all(dat$X > 0))
    expect_true(all(dat$Delta %in% c(0, 1)))
    expect_equal(dat$X, pmin(dat$T, dat$C, tau))
    expect_equal(
      dat$Delta,
      as.numeric(dat$T <= dat$C & dat$T < tau)
    )
    expect_equal(dat$gs_group, as.integer(dat$covariates$bili > 1.35))
    expect_equal(dat$total_censor_rate, mean(dat$Delta == 0))

    if (cens == "none") {
      expect_true(all(is.infinite(dat$C)))
      expect_equal(dat$observed_random_censor_rate, 0)
      expect_equal(dat$potential_censor_rate_at_tau, 0)
    } else {
      expect_true(all(is.finite(dat$C)))
      expect_gt(dat$observed_random_censor_rate, 0)
    }
  }
})

test_that("gen_data_uno independent censoring hits about 50% by tau", {
  set.seed(11)
  dat <- gen_data_uno(4000, beta_true, tau, pbc_pool, censoring = "independent")
  expect_equal(dat$potential_censor_rate_at_tau, 0.5, tolerance = 0.05)
})

test_that("gen_data_uno rejects unknown censoring types", {
  expect_error(
    gen_data_uno(10, beta_true, tau, pbc_pool, censoring = "bogus"),
    "should be one of"
  )
})

test_that("make_ah_covariates and make_cens_covariates pick the right columns", {
  set.seed(12)
  dat <- gen_data_uno(20, beta_true, tau, pbc_pool)
  ah <- make_ah_covariates(dat)
  expect_equal(colnames(ah), c("age", "log_bilirubin", "albumin"))
  expect_equal(unname(ah[, "age"]), dat$covariates$age)
  cens <- make_cens_covariates(dat)
  expect_equal(colnames(cens), c("age", "log_bilirubin"))
})

test_that("make_censoring_lp_quantile_group makes balanced quartile groups", {
  set.seed(13)
  dat <- gen_data_uno(400, beta_true, tau, pbc_pool, censoring = "covariate_dependent")
  g <- make_censoring_lp_quantile_group(dat, tau, n_groups = 4)
  expect_length(g, 400)
  expect_setequal(unique(g), 1:4)
  expect_true(all(abs(table(g) - 100) <= 2))
})
