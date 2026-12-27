# Tests for censoring weights and the PO / AH-Cox / GMM estimators.

# With no censoring, pseudo-observations for F(tau) and RMST(tau) are
# exactly I(T < tau) and min(T, tau), and IPCW weights are all 1.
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

test_that("safe_ahreg_call rejects strata together with censoring covariates", {
  set.seed(22)
  dat <- gen_data_uno(50, beta_true, tau, pbc_pool)
  expect_error(
    safe_ahreg_call(dat$X, dat$Delta, make_ah_covariates(dat), tau = tau,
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

test_that("AH input failures retain the reason", {
  expect_match(attempt(safe_ahreg_call(c(1, 2), c(1, 1), matrix(NA_real_, 2, 3), tau = 7))$error,
               "finite covariates")
})

test_that("fit_GMM_AHCox_with_se recovers the truth with oracle moments", {
  set.seed(24)
  dat <- gen_data_uno(1000, beta_true, tau, pbc_pool, shape = 2, censoring = "none")
  out <- fit_GMM_AHCox_with_se(
    dat$Z, oracle_po(dat), oracle_ipcw(dat), fit_AHCox_uno_with_ipcw(dat, tau)$beta
  )
  expect_close_to_truth(out$beta, out$se)
})

test_that("GMM reports the missing input", {
  Z <- cbind(1, matrix(0, 5, 3))
  expect_error(fit_GMM_AHCox_with_se(Z, NULL, list(), beta_true), "Missing PO or AH")
})

test_that("PO reports missing pseudo-values", {
  expect_error(fit_PO_with_se(matrix(1, 3, 4), NULL, beta_true), "Missing PO")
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

test_that("run_sim fills every active method and omits disabled fits", {
  skip_if_not(has_sim_packages(), "pseudo, rootSolve and eventglm required")
  set.seed(28)
  active <- setdiff(estimator_names, "PO_covariate_dependent")
  sim <- run_sim(nsim = 2, n = 300, beta = beta_true, tau = tau, pbc_pool = pbc_pool,
                 shape = 1, censoring = "independent", methods = active,
                 po_cd_ipcw_method = "binder")
  expect_equal(names(sim$beta), active)
  for (slot in active) {
    expect_true(all(is.finite(sim$beta[[slot]])), info = slot)
    expect_true(all(is.finite(sim$se[[slot]])), info = slot)
  }
  expect_false("PO_covariate_dependent" %in% names(sim$beta))
})

test_that("a failed stratum leaves unrelated fits available", {
  skip_if_not(has_sim_packages())
  set.seed(17)
  x <- gen_data_uno(300, beta_true, tau, pbc_pool, censoring = "independent")
  x$gs_group <- x$Delta
  a <- estimate_methods(x, tau, c("PO-only", "PO_group_specific",
                                 "Stacked-GMM-POGS-AH-Cox", "AH-Cox-only"), "binder")
  expect_match(a[["PO_group_specific"]]$error, "No observed event")
  expect_match(a[["Stacked-GMM-POGS-AH-Cox"]]$error, "No observed event")
  expect_true(all(is.finite(a[["PO-only"]]$beta)))
  expect_true(all(is.finite(a[["AH-Cox-only"]]$beta)))
})
