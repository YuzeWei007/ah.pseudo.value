# Tests for censoring weights and the PO / AH-Cox / GMM estimators.

# With no censoring, pseudo-observations for F(tau) and RMST(tau) are
# exactly I(T <= tau) and min(T, tau), and IPCW weights are all 1.
oracle_po <- function(dat) {
  list(F = as.numeric(dat$X < tau & dat$Delta == 1), R = pmin(dat$X, tau))
}

oracle_ipcw <- function(dat) {
  list(
    weight = rep(1, length(dat$X)),
    event_tau = as.numeric(dat$X < tau & dat$Delta == 1),
    time_tau = pmin(dat$X, tau)
  )
}

# |estimate - truth| <= k * SE for every coefficient.
expect_close_to_truth <- function(beta_hat, se_hat, truth = beta_true, k = 4) {
  expect_true(all(is.finite(beta_hat)))
  expect_true(all(is.finite(se_hat)))
  expect_true(all(se_hat > 0))
  expect_true(all(abs(beta_hat - truth) <= k * se_hat))
}

test_that("kmcens2 gives unit weights without censoring", {
  time <- c(1, 2, 3, 4, 8, 9)
  status <- c(1, 1, 1, 1, 1, 1)
  km <- kmcens2(time, status, tau = 7)
  expect_true(all(km$surv == 1))
  expect_equal(km$distinct, sort(unique(c(time, 7))))
  expect_equal(km$ipcw, rep(1, 6))
})

test_that("kmcens2 matches the Kaplan-Meier censoring survivor function", {
  set.seed(20)
  n <- 80
  time <- round(rexp(n, 0.2), 2)
  status <- rbinom(n, 1, 0.6)
  km <- kmcens2(time, status, tau = 5)

  expect_equal(km$surv[1], 1)
  expect_true(all(diff(km$surv) <= 0))

  # surv is the left-continuous G(t-) on the distinct grid.
  fit <- survfit(Surv(time, 1 - status) ~ 1)
  G_left <- stepfun(fit$time, c(1, fit$surv), right = TRUE)
  expect_equal(km$surv, G_left(km$distinct), tolerance = 1e-10)

  # Censored-before-tau subjects get weight 0; others get 1 / G.
  cens_before <- time < 5 & status == 0
  expect_true(all(km$ipcw[cens_before] == 0))
  expect_true(all(km$ipcw[!cens_before] >= 1))
  expect_equal(dim(km$Mi), c(n, length(km$distinct)))
})

test_that("ahreg recovers the truth without censoring (KM weights)", {
  set.seed(21)
  dat <- gen_data_uno(800, beta_true, tau, pbc_pool, censoring = "none")
  fit <- ahreg(dat$X, dat$Delta, make_ah_covariates(dat), tau = tau)
  expect_s3_class(fit, "ahreg")
  expect_equal(nrow(fit$result), 4)
  expect_equal(fit$ipcw_information$ipcw, rep(1, 800))
  expect_close_to_truth(as.numeric(fit$beta), fit$result$SE)
})

test_that("ahreg rejects strata together with censoring covariates", {
  set.seed(22)
  dat <- gen_data_uno(50, beta_true, tau, pbc_pool)
  expect_error(
    ahreg(dat$X, dat$Delta, make_ah_covariates(dat), tau = tau,
          strata = rep(1, 50), covariates4cens = make_cens_covariates(dat)),
    "Cannot specify both"
  )
})

test_that("fit_AHCox_uno_with_ipcw handles covariate-dependent censoring", {
  set.seed(23)
  dat <- gen_data_uno(800, beta_true, tau, pbc_pool, censoring = "covariate_dependent")
  out <- fit_AHCox_uno_with_ipcw(dat, tau)
  expect_named(out, c("beta", "se", "ipcw", "fit"))
  expect_close_to_truth(out$beta, out$se)
  expect_length(out$ipcw$weight, 800)
  expect_true(all(is.finite(out$ipcw$weight)))
  expect_equal(out$ipcw$time_tau, pmin(dat$X, tau))
})

test_that("safe_ahreg_call returns NULL instead of erroring", {
  expect_null(safe_ahreg_call(c(1, 2), c(1, 1), matrix(NA_real_, 2, 3), tau = 7))
})

test_that("fit_GMM_AHCox_with_se recovers the truth with oracle moments", {
  set.seed(24)
  dat <- gen_data_uno(1000, beta_true, tau, pbc_pool, shape = 2, censoring = "none")
  out <- fit_GMM_AHCox_with_se(
    dat$Z, oracle_po(dat), oracle_ipcw(dat), beta_true,
    center_vec = get_center_from_pbc_pool(pbc_pool)
  )
  expect_close_to_truth(out$beta, out$se)
})

test_that("fit_GMM_AHCox_with_se returns NA when an input is missing", {
  Z <- cbind(1, matrix(0, 5, 3))
  out <- fit_GMM_AHCox_with_se(Z, NULL, list(), beta_true)
  expect_equal(out$beta, rep(NA_real_, 4))
  expect_equal(out$se, rep(NA_real_, 4))
})

test_that("fit_PO_with_se returns NA when PO is missing", {
  out <- fit_PO_with_se(matrix(1, 3, 4), NULL, beta_true)
  expect_equal(out, list(beta = rep(NA_real_, 4), se = rep(NA_real_, 4)))
})

test_that("fit_PO_with_se recovers the truth with oracle PO", {
  skip_if_not_installed("rootSolve")
  set.seed(25)
  dat <- gen_data_uno(1000, beta_true, tau, pbc_pool, censoring = "none")
  out <- fit_PO_with_se(dat$Z, oracle_po(dat), beta_true)
  expect_close_to_truth(out$beta, out$se)
})

test_that("get_PO reproduces the oracle values without censoring", {
  skip_if_not_installed("pseudo")
  set.seed(26)
  dat <- gen_data_uno(100, beta_true, tau, pbc_pool, censoring = "none")
  po <- get_PO(dat$X, dat$Delta, tau)
  expect_equal(po$F, oracle_po(dat)$F, tolerance = 1e-8)
  expect_equal(po$R, oracle_po(dat)$R, tolerance = 1e-8)
})

test_that("get_PO_group_specific returns finite PO of the right length", {
  skip_if_not_installed("eventglm")
  set.seed(27)
  dat <- gen_data_uno(150, beta_true, tau, pbc_pool, censoring = "group_specific")
  po <- get_PO_group_specific(dat$X, dat$Delta, tau, dat$gs_group)
  expect_length(po$F, 150)
  expect_length(po$R, 150)
  expect_true(all(is.finite(c(po$F, po$R))))
  expect_error(get_PO_group_specific(dat$X, dat$Delta, tau, 1:3), "same length")
})

test_that("one_run and run_sim fill every active estimator slot", {
  skip_if_not(has_sim_packages(), "pseudo, rootSolve and eventglm required")
  set.seed(28)
  sim <- run_sim(
    nsim = 2, n = 300, beta = beta_true, tau = tau, pbc_pool = pbc_pool,
    censoring = "independent",
    run_PO_group_specific = TRUE,
    run_GMM_PO_GS = TRUE,
    run_PO_group_specific_quantileCensoring = TRUE,
    run_GMM_PO_GS_quantileCensoring = TRUE
  )
  expect_equal(names(sim$res$beta), result_slots)
  active <- setdiff(result_slots, "PO_covariate_dependent")
  for (slot in active) {
    expect_true(all(is.finite(sim$res$beta[[slot]])), info = slot)
    expect_true(all(is.finite(sim$res$se[[slot]])), info = slot)
  }
  expect_true(all(is.na(sim$res$beta$PO_covariate_dependent)))
})
