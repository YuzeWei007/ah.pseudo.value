# The adjusted SEs as wired into estimate_methods(), run_sim() and summ_all().

active <- setdiff(estimator_names, "PO_covariate_dependent")
qc_methods <- grep("quantileCensoring", active, value = TRUE)

# Replace a project function for the duration of one test.
local_replace <- function(name, value, frame = parent.frame()) {
  env <- environment(estimate_methods)
  old <- get(name, envir = env)
  assign(name, value, envir = env)
  withr::defer(assign(name, old, envir = env), envir = frame)
}

test_that("asking for adjusted SEs changes neither the estimates nor the random numbers", {
  skip_if_not(has_sim_packages())
  for (censoring in c("none", "independent", "group_specific", "covariate_dependent")) {
    run <- function(correct_se) {
      set.seed(401)
      out <- run_sim(2, 300, beta_true, tau, pbc_pool, 1, censoring, active, "binder", correct_se)
      list(out = out, state = .Random.seed)
    }
    a <- run(FALSE)
    b <- run(TRUE)
    expect_identical(a$out$beta, b$out$beta, info = censoring)
    expect_identical(a$state, b$state, info = censoring)
    expect_identical(a$out$rates, b$out$rates, info = censoring)
    # The old SE is kept as the working SE, except for AH-Cox, which was already adjusted.
    others <- setdiff(active, "AH-Cox-only")
    expect_identical(a$out$se[others], b$out$se_working[others], info = censoring)
    expect_identical(a$out$se[["AH-Cox-only"]], b$out$se[["AH-Cox-only"]], info = censoring)
    expect_true(all(b$out$status == "ok"), info = censoring)
  }
})

test_that("the QC approximation is the fixed-strata formula at the groups used in the fit", {
  skip_if_not(has_sim_packages())
  set.seed(402)
  n <- 250
  dat <- gen_data_uno(n, beta_true, tau, pbc_pool, censoring = "covariate_dependent")
  fits <- estimate_methods(dat, tau, active, "binder", correct_se = TRUE)
  types <- vapply(fits, `[[`, "", "se_type")
  expect_equal(unname(types[qc_methods]), rep("corrected_fixed_strata_approx", 2))
  expect_true(all(types[setdiff(active, qc_methods)] == "corrected"))

  g <- make_censoring_lp_quantile_group(dat, tau)
  expect_equal(length(unique(g)), 4L)
  W <- make_cens_covariates(dat)
  ah <- fit_AHCox_uno_with_ipcw(dat, tau)
  po <- get_PO_group_specific(dat$X, dat$Delta, tau, g)
  b_po <- fits[[qc_methods[1]]]$beta
  b_gmm <- fits[[qc_methods[2]]]$beta

  # Exact assembly, with QC groups and pooled: Cox censoring terms and the PO terms,
  # both at the GMM solution.
  psi_AH <- AH_moment_IF_at_beta(b_gmm, dat$Z, dat$X, dat$Delta, tau, ah$fit$ipcw_information, W)
  psi_PO <- PO_moment_IF_at_beta(b_gmm, dat$Z, dat$X, dat$Delta, tau, po, g)$total
  expect_equal(fits[[qc_methods[2]]]$se_adjusted,
               GMM_variance(b_gmm, dat$Z, po, ah$ipcw, ah$beta, psi_AH, psi_PO)$se_corrected,
               tolerance = 1e-10)
  b <- fits[["Stacked-GMM-AH-Cox"]]$beta
  pooled <- get_PO(dat$X, dat$Delta, tau)
  expect_equal(fits[["Stacked-GMM-AH-Cox"]]$se_adjusted, GMM_variance(b, dat$Z, pooled, ah$ipcw, ah$beta,
    AH_moment_IF_at_beta(b, dat$Z, dat$X, dat$Delta, tau, ah$fit$ipcw_information, W),
    PO_moment_IF_at_beta(b, dat$Z, dat$X, dat$Delta, tau, pooled)$total)$se_corrected, tolerance = 1e-10)

  # Reference: delete-one values of the whole moment with the groups held fixed and
  # everything else (pseudo-values, censoring Cox model, weights) recomputed.
  ref <- jackknife_values(function(k) {
    w <- as.numeric(cox1(dat$X[k], censor_event(dat$X[k], dat$Delta[k], tau), W[k, ], tau = tau)$ipcw)
    ipcw <- list(weight = w, event_tau = as.numeric(dat$X[k] < tau & dat$Delta[k] == 1),
                 time_tau = dat$X[k])
    pk <- get_PO_group_specific(dat$X[k], dat$Delta[k], tau, g[k])
    c(colMeans(moment_PO(b_po, dat$Z[k, ], pk)), colMeans(moment_AHCox(b_gmm, dat$Z[k, ], ipcw)),
      colMeans(moment_PO(b_gmm, dat$Z[k, ], pk)))
  }, n)
  target_po <- PO_corrected_se(b_po, dat$Z, po, ref[, 1:4])
  target_gmm <- GMM_variance(b_gmm, dat$Z, po, ah$ipcw, ah$beta, ref[, 5:8], ref[, 9:12])$se_corrected
  expect_lt(max(abs(fits[[qc_methods[1]]]$se_adjusted / target_po - 1)), 0.03)
  expect_lt(max(abs(fits[[qc_methods[2]]]$se_adjusted / target_gmm - 1)), 0.03)
  # h1 and the AH correction are really in there.
  expect_gt(max(abs(fits[[qc_methods[1]]]$se_adjusted / fits[[qc_methods[1]]]$se - 1)), 1e-3)
  no_ah <- GMM_variance(b_gmm, dat$Z, po, ah$ipcw, ah$beta, moment_AHCox(b_gmm, dat$Z, ah$ipcw),
    PO_moment_IF_at_beta(b_gmm, dat$Z, dat$X, dat$Delta, tau, po, g)$total)$se_corrected
  expect_gt(max(abs(fits[[qc_methods[2]]]$se_adjusted / no_ah - 1)), 1e-3)
})

test_that("complete data give the exact special case for every method", {
  skip_if_not(has_sim_packages())
  set.seed(403)
  dat <- gen_data_uno(250, beta_true, tau, pbc_pool, censoring = "none")
  h1 <- PO_moment_IF_at_beta(beta_true, dat$Z, dat$X, dat$Delta, tau,
                             get_PO(dat$X, dat$Delta, tau), dat$gs_group)$h1
  expect_true(all(h1 == 0))
  fits <- estimate_methods(dat, tau, active, "binder", correct_se = TRUE)
  for (m in active) {
    expect_equal(fits[[m]]$se_type, "corrected", info = m)   # no strata were estimated
    expect_equal(unname(fits[[m]]$se_adjusted), unname(fits[[m]]$se_working), tolerance = 1e-6, info = m)
  }
  expect_identical(fits[[qc_methods[1]]]$beta, fits[["PO-only"]]$beta)
  expect_identical(fits[[qc_methods[1]]]$se_adjusted, fits[["PO-only"]]$se_adjusted)
})

test_that("GMM variance agrees with an independent calculation on the raw moment scale", {
  skip_if_not(has_sim_packages())
  set.seed(404)
  n <- 250
  dat <- gen_data_uno(n, beta_true, tau, pbc_pool, censoring = "independent")
  W <- make_cens_covariates(dat)
  ah <- fit_AHCox_uno_with_ipcw(dat, tau)
  po <- get_PO(dat$X, dat$Delta, tau)
  b <- fit_GMM_AHCox_with_se(dat$Z, po, ah$ipcw, ah$beta)$beta
  psi_AH <- AH_moment_IF_at_beta(b, dat$Z, dat$X, dat$Delta, tau, ah$fit$ipcw_information, W)
  psi_PO <- PO_moment_IF_at_beta(b, dat$Z, dat$X, dat$Delta, tau, po)$total

  # Raw moments g_raw, analytic derivative G, and the weight implied by centring and
  # scaling at the start: W_raw = T'T with T = S^-1 (I_2 x L').
  L <- diag(4)
  L[1, -1] <- -colMeans(dat$Z[, -1])
  T0 <- rbind(cbind(t(L), matrix(0, 4, 4)), cbind(matrix(0, 4, 4), t(L)))
  start <- cbind(moment_AHCox(ah$beta, dat$Z, ah$ipcw), moment_PO(ah$beta, dat$Z, po)) %*% t(T0)
  TT <- T0 / apply(start, 2, sd)
  mu <- exp(as.numeric(dat$Z %*% b))
  G <- rbind(-crossprod(dat$Z, dat$Z * (ah$ipcw$weight * mu * ah$ipcw$time_tau)),
             -crossprod(dat$Z, dat$Z * (mu * po$R))) / n
  A <- solve(crossprod(TT %*% G), t(TT %*% G)) %*% TT
  se_from <- function(Omega) sqrt(diag(A %*% Omega %*% t(A)) / n)
  Omega <- cov(cbind(psi_AH, psi_PO)) * (n - 1) / n
  v <- GMM_variance(b, dat$Z, po, ah$ipcw, ah$beta, psi_AH, psi_PO)
  expect_equal(v$se_corrected, unname(se_from(Omega)), tolerance = 1e-6)
  # Dropping the cross-covariance would be visible.
  Omega[1:4, 5:8] <- Omega[5:8, 1:4] <- 0
  expect_gt(max(abs(v$se_corrected / se_from(Omega) - 1)), 0.05)
})

test_that("an AH failure leaves the PO fits and their adjusted SEs in place", {
  skip_if_not(has_sim_packages())
  set.seed(405)
  dat <- gen_data_uno(300, beta_true, tau, pbc_pool, censoring = "independent")
  local_replace("fit_AHCox_uno_with_ipcw", function(...) stop("planted AH failure"))
  fits <- estimate_methods(dat, tau, active, "binder", correct_se = TRUE)
  for (m in grep("^PO", active, value = TRUE)) {
    expect_null(fits[[m]]$error, info = m)
    expect_true(all(is.finite(fits[[m]]$se_adjusted)), info = m)
  }
  for (m in grep("GMM|AH-Cox-only", active, value = TRUE))
    expect_match(fits[[m]]$error, "planted AH failure", info = m)
})

test_that("a failed adjusted SE is logged, left missing and never replaced", {
  skip_if_not(has_sim_packages())
  local_replace("GMM_variance", function(...) stop("planted GMM variance failure"))
  set.seed(406)
  res <- run_sim(2, 300, beta_true, tau, pbc_pool, 1, "independent", active, "binder", TRUE)
  gmm <- grep("GMM", active, value = TRUE)
  for (m in gmm) {
    expect_true(all(is.finite(res$beta[[m]])), info = m)
    expect_true(all(is.na(res$se[[m]])), info = m)
    expect_true(all(is.finite(res$se_working[[m]])), info = m)
    expect_equal(unname(res$status[, m]), rep("SE failed", 2), info = m)
  }
  expect_true(all(res$status[, setdiff(active, gmm)] == "ok"))
  expect_equal(nrow(res$failures), 6)
  expect_true(all(res$failures$Stage == "SE" & grepl("planted", res$failures$Reason)))

  s <- summ_all(res, make_setting_grid(2)[2, ], beta_true)
  z <- s[s$Estimator == gmm[1], ]
  expect_true(all(z$N_est == 2 & z$N_se == 0 & z$N_se_working == 2))
  expect_true(all(is.na(z$Mean_SE)) && all(is.finite(z$Empirical_SD)))
})

test_that("failure reasons are the real ones, and undefined adjusted SEs keep the working SE", {
  skip_if_not(has_sim_packages())
  local_replace("AH_working_se", function(...) stop("planted AH working failure"))
  set.seed(407)
  res <- run_sim(1, 300, beta_true, tau, pbc_pool, 1, "independent",
                 c("AH-Cox-only", "PO_covariate_dependent"), "binder", TRUE)
  f <- res$failures
  expect_equal(nrow(f), 2)
  expect_match(f$Reason[f$Estimator == "AH-Cox-only" & f$Stage == "working SE"], "planted")
  expect_match(f$Reason[f$Estimator == "PO_covariate_dependent" & f$Stage == "SE"], "not defined")
  expect_equal(unname(res$status[1, ]), c("ok", "SE failed"))
  expect_true(all(is.finite(res$se_working$PO_covariate_dependent)))
  # Nothing evaluated: the checks exist and are missing.
  local_replace("gen_data_uno", function(...) stop("planted generation failure"))
  res <- run_sim(1, 300, beta_true, tau, pbc_pool, 1, "none", active, "binder", TRUE)
  expect_equal(dim(res$checks), c(1L, 5L))
  expect_true(all(is.na(res$checks)))
})

test_that("summaries carry the variance type and its scope", {
  expect_equal(variance_scope("PO-only", "independent"), "covered")
  expect_equal(variance_scope("PO-only", "group_specific"), "stress test")
  expect_equal(variance_scope("PO_group_specific", "group_specific"), "covered")
  expect_equal(variance_scope("AH-Cox-only", "group_specific"), "stress test")
  expect_equal(variance_scope("AH-Cox-only", "covariate_dependent"), "covered")
  expect_equal(variance_scope("Stacked-GMM-POGS-AH-Cox", "group_specific"), "stress test")
  expect_equal(variance_scope(qc_methods[2], "none"), "covered")
  expect_equal(variance_scope(qc_methods[1], "independent"), "fixed-strata approximation")
  expect_equal(variance_scope(qc_methods[1], "group_specific"), "fixed-strata approximation")
  both <- "fixed-strata approximation, stress test"
  expect_equal(variance_scope(qc_methods[2], "group_specific"), both)
  expect_equal(variance_scope(qc_methods[1], "covariate_dependent"), both)
  expect_equal(variance_scope(qc_methods[2], "covariate_dependent"), both)
  expect_equal(variance_scope("PO_covariate_dependent", "none"), "not defined")

  res <- fake_run_sim(10)
  res$se_working <- lapply(res$se, function(x) 2 * x)
  res$se_type <- matrix("corrected", 10, length(res$beta), dimnames = list(NULL, names(res$beta)))
  s <- summ_all(res, make_setting_grid(10)[1, ], beta_true)
  ok <- s$N_se > 0
  expect_equal(s$Mean_SE_working[ok], 2 * s$Mean_SE[ok])
  expect_true(all(s$Variance_type[ok] == "corrected"))
})
