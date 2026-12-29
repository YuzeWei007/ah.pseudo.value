# Tests for the influence contributions and corrected standard errors.
# Reference values come from brute-force delete-one recomputation, which uses
# none of the formulas under test.

beta_raw <- unname(beta_true)

# jackknife_values() is in helper-setup.R.

# Largest column-wise RMS error relative to the reference column SD.
relative_error <- function(x, ref) {
  max(sqrt(colMeans((x - ref)^2)) / apply(ref, 2, sd))
}

round_times <- function(dat, grid = 0.25) {
  dat$X <- ifelse(dat$X < tau, pmin(ceiling(dat$X / grid) * grid, tau), tau)
  dat$Delta[dat$X >= tau] <- 0
  dat
}

test_that("AH influence at the AH solution reproduces ahreg() elementwise", {
  set.seed(301)
  dat <- gen_data_uno(250, beta_true, tau, pbc_pool, censoring = "independent")
  covariates <- make_ah_covariates(dat)

  km <- ahreg(dat$X, dat$Delta, covariates, tau = tau)
  psi <- AH_moment_IF_at_beta(as.numeric(km$beta), dat$Z, dat$X, dat$Delta, tau,
                              km$ipcw_information)
  expect_lt(max(abs(psi - km$variance_information$Ui)), 1e-9)

  W <- make_cens_covariates(dat)
  cox <- ahreg(dat$X, dat$Delta, covariates, tau = tau, covariates4cens = W)
  psi <- AH_moment_IF_at_beta(as.numeric(cox$beta), dat$Z, dat$X, dat$Delta, tau,
                              cox$ipcw_information, covariates4cens = W)
  expect_lt(max(abs(psi - cox$variance_information$Ui)), 1e-9)

  one <- ahreg(dat$X, dat$Delta, covariates, tau = tau, covariates4cens = W[, 1, drop = FALSE])
  psi <- AH_moment_IF_at_beta(as.numeric(one$beta), dat$Z, dat$X, dat$Delta, tau,
                              one$ipcw_information, covariates4cens = W[, 1, drop = FALSE])
  expect_lt(max(abs(psi - one$variance_information$Ui)), 1e-9)

  # Stratified KM. ahreg() stores only one stratum's KM fit, so rebuild the weights.
  g <- dat$gs_group
  w <- numeric(length(g))
  for (k in unique(g)) w[g == k] <- kmcens2(dat$X[g == k], dat$Delta[g == k], tau)$ipcw
  strat <- ahreg(dat$X, dat$Delta, covariates, tau = tau, strata = g)
  psi <- AH_moment_IF_at_beta(as.numeric(strat$beta), dat$Z, dat$X, dat$Delta, tau,
                              list(ipcw = w), strata = g)
  expect_lt(max(abs(psi - strat$variance_information$Ui)), 1e-9)

  # Events and censorings at the same time: G is evaluated just before the event.
  tied <- round_times(dat, 1)
  expect_true(any(tied$X[tied$Delta == 1] %in% tied$X[tied$Delta == 0 & tied$X < tau]))
  km <- ahreg(tied$X, tied$Delta, covariates, tau = tau)
  psi <- AH_moment_IF_at_beta(as.numeric(km$beta), tied$Z, tied$X, tied$Delta, tau,
                              km$ipcw_information)
  expect_lt(max(abs(psi - km$variance_information$Ui)), 1e-9)
})

test_that("AH influence away from the AH solution matches a full jackknife", {
  set.seed(302)
  n <- 200
  dat <- gen_data_uno(n, beta_true, tau, pbc_pool, censoring = "independent")
  W <- make_cens_covariates(dat)
  beta <- beta_raw + c(0.3, -0.01, 0.2, 0.1)
  moment <- function(k, w) {
    colMeans(moment_AHCox(beta, dat$Z[k, ], list(weight = w,
      event_tau = as.numeric(dat$X[k] < tau & dat$Delta[k] == 1), time_tau = pmin(dat$X[k], tau))))
  }
  cens <- censor_event(dat$X, dat$Delta, tau)

  km_ref <- jackknife_values(function(k) moment(k, kmcens2(dat$X[k], dat$Delta[k], tau)$ipcw), n)
  km <- AH_moment_IF_at_beta(beta, dat$Z, dat$X, dat$Delta, tau,
                             kmcens2(dat$X, dat$Delta, tau))
  expect_lt(relative_error(km, km_ref), 0.05)

  cox_weights <- function(k) as.numeric(cox1(dat$X[k], cens[k], W[k, ], tau = tau)$ipcw)
  cox_ref <- jackknife_values(function(k) moment(k, cox_weights(k)), n)
  cox <- AH_moment_IF_at_beta(beta, dat$Z, dat$X, dat$Delta, tau,
                              cox1(dat$X, cens, W, tau = tau), covariates4cens = W)
  expect_lt(relative_error(cox, cox_ref), 0.05)
  # The uncorrected contribution is not close, so the check has power.
  naive <- moment_AHCox(beta, dat$Z, list(weight = cox_weights(seq_len(n)),
    event_tau = as.numeric(dat$X < tau & dat$Delta == 1), time_tau = dat$X))
  expect_gt(relative_error(naive, cox_ref), 0.15)
})

test_that("the second-order kernel equals a finite-difference derivative of the KM functional", {
  set.seed(303)
  n <- 40
  dat <- round_times(gen_data_uno(n, beta_true, tau, pbc_pool, censoring = "independent"), 0.5)
  functional <- function(w) {
    u <- sort(unique(dat$X[dat$Delta == 1]))
    S <- cumprod(1 - vapply(u, function(v) sum(w[dat$X == v & dat$Delta == 1]) / sum(w[dat$X >= v]),
                            numeric(1)))
    c(1 - tail(S, 1), sum(diff(c(0, u, tau)) * c(1, S)))
  }
  P <- rep(1 / n, n)
  e <- 1e-3
  mixed <- function(i, j) {
    di <- (seq_len(n) == i) - P
    dj <- (seq_len(n) == j) - P
    (functional(P + e * di + e * dj) - functional(P + e * di - e * dj) -
       functional(P - e * di + e * dj) + functional(P - e * di - e * dj)) / (4 * e^2)
  }
  # With weights n * I(i = i0) the projection is the kernel itself.
  zero <- matrix(0, n, 1)
  for (i in c(1, 7, 23)) {
    unit <- matrix(n * (seq_len(n) == i), n, 1)
    ref <- vapply(seq_len(n), function(j) mixed(i, j), numeric(2))
    expect_equal(as.numeric(KM_second_order_projection(dat$X, dat$Delta, tau, unit, zero)),
                 ref[1, ], tolerance = 1e-3)
    expect_equal(-as.numeric(KM_second_order_projection(dat$X, dat$Delta, tau, zero, unit)),
                 ref[2, ], tolerance = 1e-3)
  }
})

test_that("PO influence matches a jackknife of the whole moment, pooled and stratified", {
  skip_if_not(has_sim_packages())
  for (stratified in c(FALSE, TRUE)) {
    set.seed(304)
    n <- 200
    dat <- round_times(gen_data_uno(n, beta_true, tau, pbc_pool, censoring =
      if (stratified) "group_specific" else "independent"))
    g <- if (stratified) dat$gs_group else rep(1L, n)
    pseudo_values <- function(k) get_PO_group_specific(dat$X[k], dat$Delta[k], tau, g[k])
    ref <- jackknife_values(function(k)
      colMeans(moment_PO(beta_raw, dat$Z[k, ], pseudo_values(k))), n)
    psi <- PO_moment_IF_at_beta(beta_raw, dat$Z, dat$X, dat$Delta, tau,
                                pseudo_values(seq_len(n)), g)
    expect_lt(relative_error(psi$total, ref), 0.02)
    expect_gt(relative_error(psi$plug_in, ref), 0.05)
    expect_lt(max(abs(colMeans(psi$h1))), 1e-10)
  }
})

test_that("without censoring there is nothing to correct", {
  skip_if_not(has_sim_packages())
  set.seed(305)
  dat <- gen_data_uno(200, beta_true, tau, pbc_pool, censoring = "none")
  ah <- fit_AHCox_uno_with_ipcw(dat, tau)
  po <- get_PO(dat$X, dat$Delta, tau)
  expect_lt(max(abs(PO_moment_IF_at_beta(beta_raw, dat$Z, dat$X, dat$Delta, tau, po)$h1)), 1e-10)
  p <- fit_PO_with_se(dat$Z, po, ah$beta)
  g <- fit_GMM_AHCox_with_se(dat$Z, po, ah$ipcw, ah$beta)
  se <- corrected_se(dat$Z, dat$X, dat$Delta, tau, po, ah, ah$ipcw, p$beta, g$beta)
  expect_equal(se$PO, p$se, tolerance = 1e-8)
  expect_equal(se$GMM, g$se, tolerance = 1e-6)
})

test_that("corrected GMM variance uses the fitted objective and matches a recomputed jackknife", {
  skip_if_not(has_sim_packages())
  set.seed(306)
  n <- 250
  dat <- gen_data_uno(n, beta_true, tau, pbc_pool, censoring = "independent")
  W <- make_cens_covariates(dat)
  pick <- function(k) list(Z = dat$Z[k, ], X = dat$X[k], Delta = dat$Delta[k],
                           covariates = dat$covariates[k, ])
  fit <- function(k) {
    d <- pick(k)
    ah <- fit_AHCox_uno_with_ipcw(d, tau)
    po <- get_PO(d$X, d$Delta, tau)
    list(ah = ah, po = po, gmm = fit_GMM_AHCox_with_se(d$Z, po, ah$ipcw, ah$beta),
         alone = fit_PO_with_se(d$Z, po, ah$beta))
  }
  full <- fit(seq_len(n))
  se <- corrected_se(dat$Z, dat$X, dat$Delta, tau, full$po, full$ah, full$ah$ipcw,
                     full$alone$beta, full$gmm$beta, covariates4cens = W)
  expect_equal(se$GMM_working, full$gmm$se, tolerance = 1e-6)
  psi_alone <- PO_moment_IF_at_beta(full$alone$beta, dat$Z, dat$X, dat$Delta, tau, full$po)$total
  expect_equal(se$PO, PO_corrected_se(full$alone$beta, dat$Z, full$po, psi_alone), tolerance = 1e-10)

  # Influence contributions evaluated at the GMM solution, not at the AH solution.
  psi <- AH_moment_IF_at_beta(full$gmm$beta, dat$Z, dat$X, dat$Delta, tau,
                              full$ah$fit$ipcw_information, W)
  expect_equal(dim(psi), c(n, 4L))
  expect_gt(max(abs(psi - full$ah$fit$variance_information$Ui)), 1e-4)

  # Feeding the raw moments through the same path must return the working SE.
  # Swapping the blocks must not, so the AH-then-PO order is checked too.
  raw_AH <- moment_AHCox(full$gmm$beta, dat$Z, full$ah$ipcw)
  raw_PO <- moment_PO(full$gmm$beta, dat$Z, full$po)
  same <- GMM_variance(full$gmm$beta, dat$Z, full$po, full$ah$ipcw, full$ah$beta, raw_AH, raw_PO)
  swapped <- GMM_variance(full$gmm$beta, dat$Z, full$po, full$ah$ipcw, full$ah$beta, raw_PO, raw_AH)
  expect_equal(same$se_corrected, full$gmm$se, tolerance = 1e-6)
  expect_gt(max(abs(swapped$se_corrected / full$gmm$se - 1)), 1e-3)

  # Reference covariance: delete-one values of the stacked moment at the fixed GMM
  # estimate, with pseudo-values, censoring model and weights recomputed each
  # time. Comparing refitted estimators instead would mix in the finite-sample
  # shortfall common to all sandwich SEs, including the standalone AH SE.
  b <- full$gmm$beta
  ref <- jackknife_values(function(k) {
    d <- pick(k)
    w <- as.numeric(cox1(d$X, censor_event(d$X, d$Delta, tau), W[k, ], tau = tau)$ipcw)
    ipcw <- list(weight = w, event_tau = as.numeric(d$X < tau & d$Delta == 1), time_tau = d$X)
    c(colMeans(moment_AHCox(b, d$Z, ipcw)), colMeans(moment_PO(b, d$Z, get_PO(d$X, d$Delta, tau))))
  }, n)
  target <- GMM_variance(b, dat$Z, full$po, full$ah$ipcw, full$ah$beta, ref[, 1:4], ref[, 5:8])
  expect_equal(se$GMM, target$se_corrected, tolerance = 0.01)
  # The off-diagonal block is right too, not only the two marginal variances.
  stacked <- cbind(psi, PO_moment_IF_at_beta(b, dat$Z, dat$X, dat$Delta, tau, full$po)$total)
  expect_equal(cor(stacked)[1:4, 5:8], cor(ref)[1:4, 5:8], tolerance = 0.01, ignore_attr = TRUE)
})

test_that("corrected_se handles KM weights with fixed strata, the route used for POPLAR", {
  skip_if_not(has_sim_packages())
  set.seed(308)
  n <- 250
  dat <- gen_data_uno(n, beta_true, tau, pbc_pool, censoring = "group_specific")
  g <- dat$gs_group
  ah <- safe_ahreg_call(dat$X, dat$Delta, make_ah_covariates(dat), tau)
  inputs <- function(k) list(
    ipcw = list(weight = kmcens2(dat$X[k], dat$Delta[k], tau)$ipcw,
                event_tau = as.numeric(dat$X[k] < tau & dat$Delta[k] == 1), time_tau = dat$X[k]),
    po = get_PO_group_specific(dat$X[k], dat$Delta[k], tau, g[k]))
  full <- inputs(seq_len(n))
  b_po <- fit_PO_with_se(dat$Z, full$po, ah$beta)$beta
  b_gmm <- fit_GMM_AHCox_with_se(dat$Z, full$po, full$ipcw, ah$beta)$beta
  se <- corrected_se(dat$Z, dat$X, dat$Delta, tau, full$po, ah, full$ipcw, b_po, b_gmm, strata = g)

  # Exact assembly: each block at its own estimate, strata for PO only, KM
  # correction in the AH block.
  po_if <- function(b, strata) PO_moment_IF_at_beta(b, dat$Z, dat$X, dat$Delta, tau, full$po, strata)
  psi_AH <- AH_moment_IF_at_beta(b_gmm, dat$Z, dat$X, dat$Delta, tau, list(ipcw = full$ipcw$weight))
  gmm_se <- function(a, b) GMM_variance(b_gmm, dat$Z, full$po, full$ipcw, ah$beta, a, b)$se_corrected
  expect_equal(se$PO, PO_corrected_se(b_po, dat$Z, full$po, po_if(b_po, g)$total), tolerance = 1e-10)
  expect_equal(se$GMM, gmm_se(psi_AH, po_if(b_gmm, g)$total), tolerance = 1e-10)

  # Reference with weights and stratified pseudo-values recomputed per deletion.
  ref <- jackknife_values(function(k) {
    x <- inputs(k)
    c(colMeans(moment_PO(b_po, dat$Z[k, ], x$po)), colMeans(moment_AHCox(b_gmm, dat$Z[k, ], x$ipcw)),
      colMeans(moment_PO(b_gmm, dat$Z[k, ], x$po)))
  }, n)
  expect_lt(max(abs(se$PO / PO_corrected_se(b_po, dat$Z, full$po, ref[, 1:4]) - 1)), 0.03)
  expect_lt(max(abs(se$GMM / gmm_se(ref[, 5:8], ref[, 9:12]) - 1)), 0.03)
  # Pooled h1 is the wrong correction here and the reference can tell.
  wrong <- PO_corrected_se(b_po, dat$Z, full$po, po_if(b_po, NULL)$total)
  expect_gt(max(abs(wrong / PO_corrected_se(b_po, dat$Z, full$po, ref[, 1:4]) - 1)), 0.03)
})

test_that("GMM corrected SEs are invariant to shifting a covariate, except the intercept", {
  skip_if_not(has_sim_packages())
  set.seed(307)
  dat <- gen_data_uno(250, beta_true, tau, pbc_pool, censoring = "independent")
  W <- make_cens_covariates(dat)
  ah <- fit_AHCox_uno_with_ipcw(dat, tau)
  po <- get_PO(dat$X, dat$Delta, tau)
  g <- fit_GMM_AHCox_with_se(dat$Z, po, ah$ipcw, ah$beta)
  shift <- function(b) c(b[1] + 50 * b[2], b[-1])
  Z2 <- dat$Z
  Z2[, 2] <- Z2[, 2] - 50
  a <- corrected_se(dat$Z, dat$X, dat$Delta, tau, po, ah, ah$ipcw, NULL, g$beta, W)
  ah2 <- ah
  ah2$beta <- shift(ah$beta)
  b <- corrected_se(Z2, dat$X, dat$Delta, tau, po, ah2, ah$ipcw, NULL, shift(g$beta), W)
  expect_equal(a$GMM[-1], b$GMM[-1], tolerance = 1e-6)
})

test_that("influence helpers reject inputs outside their scope", {
  Z <- cbind(1, c(0, 1, 0, 1))
  po <- list(F = rep(0.5, 4), R = rep(1, 4))
  expect_error(PO_moment_IF_at_beta(c(0, 0), Z, c(1, 2, 3, 5), c(1, 0, 1, 1), 5, po),
               "reaching the horizon")
  expect_error(PO_moment_IF_at_beta(c(0, 0), Z, c(1, 2, 3, 4), c(1, 0, 1, 1), 5, po),
               "Follow-up ends")
  expect_error(AH_moment_IF_at_beta(c(0, 0), Z, 1:4, rep(1, 4), 5, list(ipcw = rep(1, 4)),
                                    covariates4cens = Z, strata = 1:4), "both strata")
  expect_error(AH_moment_IF_at_beta(c(0, 0), Z, 1:4, rep(1, 4), 5, list(ipcw = rep(1, 4)),
                                    covariates4cens = Z), "cox1 fit")
})

test_that("bootstrap_wald works on the coefficient scale", {
  out <- bootstrap_wald(log(c(2, 2)), c(0.1, NA))
  expect_equal(out$Lower[1], 2 * exp(-qnorm(.975) * 0.1))
  # A moderate P value, so that a one-sided formula would fail.
  expect_equal(bootstrap_wald(log(2), 0.4)$P_value, 2 * (1 - pnorm(log(2) / 0.4)))
  expect_true(all(is.na(out[2, ])))
})
