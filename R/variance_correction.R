# ============================================================
# variance_correction.R
# Influence-function based standard errors for the PO and stacked GMM fits.
#
# Source R/utility.R first. Nothing here changes a point estimate: every
# function takes a fitted coefficient vector and returns a variance.
#
# Terminology used in outputs
#   se_working   : sandwich that treats pseudo-values and IPCW weights as fixed
#   se_corrected : sandwich built from the full influence contributions below
#   se_bootstrap : SD over subject-level resamples with every step repeated
#
# Variance types stored with each result
#   working                       : se_working
#   corrected                     : se_corrected, no estimated strata involved
#   corrected_fixed_strata_approx : the same formula for PO-GS-QC and
#     GMM-POGS-QC with the estimated strata treated as fixed. It leaves out the
#     estimation of the Cox coefficients and quartile boundaries that define the
#     strata. It is an approximation without a theorem behind it.
#
# Theory behind `corrected` (see variance_scope() for the simulation settings)
#   - pooled PO: censoring independent of (T, Z);
#   - PO within FIXED, prespecified strata: censoring independent of (T, Z)
#     within each stratum;
#   - AH block: correctly specified KM (possibly stratified) or Cox censoring.
# Elsewhere the formula can still be evaluated, but only as a stress test.
# ============================================================

# AH_moment_IF_at_beta()
# Input: beta (length p), design matrix Z (n x p, intercept included), the
# time/status/tau passed to ahreg(), and the censoring fit already used for the
# weights. For Cox censoring, censor_fit is the cox1 object and covariates4cens
# the matrix it was fitted to. For KM censoring, leave covariates4cens NULL and
# pass censor_fit = list(ipcw = weights), plus strata if ahreg() was stratified.
# Output: n x p influence contributions of the AH estimating function at beta.
#
# The censoring terms are those of ahreg() (2026-11-26), evaluated at beta
# instead of at the AH solution. Neither the AH model nor the censoring model is
# refitted. At the AH solution this equals variance_information$Ui.
AH_moment_IF_at_beta <- function(beta, Z, time, status, tau, censor_fit,
                                 covariates4cens = NULL, strata = NULL) {
  n <- length(time)
  Z <- as.matrix(Z)
  w <- as.numeric(censor_fit$ipcw)
  if (nrow(Z) != n || length(status) != n || length(w) != n || length(beta) != ncol(Z))
    stop("AH influence inputs have incompatible dimensions")
  if (!is.null(covariates4cens) && !is.null(strata))
    stop("Cannot specify both strata and covariates4cens")

  mu <- as.numeric(exp(pmin(Z %*% beta, 20)))
  term1 <- Z * (w * (as.numeric(time < tau) - mu * pmin(time, tau)))

  if (!is.null(covariates4cens)) {
    if (is.null(censor_fit$eta_beta_i)) stop("Cox censoring requires a cox1 fit")
    zre <- term1 * as.numeric(censor_fit$ebz)
    Wc <- as.matrix(covariates4cens) * as.numeric(censor_fit$Lam0) - censor_fit$intEbar
    K_gamma <- crossprod(zre, Wc) / n
    term2 <- as.matrix(censor_fit$eta_beta_i) %*% t(K_gamma)
    kidx <- match(pmin(time, tau), censor_fit$distinct)
    term3 <- censor_fit$eta_lam_i[, kidx, drop = FALSE] %*% zre / n
    out <- term1 + term2 + term3
  } else {
    if (is.null(strata)) strata <- rep(1L, n)
    correction <- matrix(0, n, ncol(Z))
    for (g in unique(strata)) {
      idx <- which(strata == g)
      tt <- time[idx]
      cens <- status[idx] == 0 & tt < tau
      uu <- sort(unique(tt[cens]))
      if (!length(uu)) next
      atrisk <- outer(tt, uu, ">=") * 1
      dNc <- outer(tt, uu, "==") * cens
      ybar <- colMeans(atrisk)
      dM <- dNc - sweep(atrisk, 2, colMeans(dNc) / ybar, "*")
      cumA <- row_cumsum(sweep(dM, 2, ybar, "/"))
      # int_0^{t_j-}: strictly earlier censoring times only.
      kj <- findInterval(pmin(tt, tau), uu, left.open = TRUE)
      correction[idx, ] <- cbind(0, cumA)[, kj + 1L, drop = FALSE] %*%
        term1[idx, , drop = FALSE] / length(idx)
    }
    out <- term1 + correction
  }
  dimnames(out) <- list(NULL, colnames(Z))
  out
}

row_cumsum <- function(m) {
  if (ncol(m) > 1L) for (k in 2:ncol(m)) m[, k] <- m[, k] + m[, k - 1L]
  m
}

# KM_second_order_projection()
# Input: one stratum of (X, Delta), tau, and n x p weight matrices aF and aR.
# Output: n x p matrix whose jth row is
#   n^-1 sum_i { aF_i F''(O_i, O_j) - aR_i R''(O_i, O_j) },
# where F'' and R'' are the mixed second Gateaux derivatives, at the empirical
# distribution, of F(tau) = 1 - S(tau) and R(tau) = int_0^tau S(t) dt.
#
# S is the product-limit functional prod_{u <= t} {1 - dL(u)}. With H(u) = P(X >= u),
# dM_i(u) = dN_i(u) - I(X_i >= u) dL(u), and q(u) = 1 - dL(u), put
#   b_i(u) = dM_i(u) / {H(u) q(u)},   c_i(u) = {I(X_i >= u) - H(u)} / H(u).
# Differentiating the product twice gives S''(O_i, O_j; t) = S(t) K_t(i, j) with
#   K_t(i, j) = B_i(t) B_j(t) - sum_{u <= t} b_i b_j + sum_{u <= t} (b_i c_j + b_j c_i),
# where B is the running sum of b. This is exact with ties. For continuous
# times and i != j the second sum vanishes and q = 1, which gives the kernel in
# the paper's appendix. Without censoring the kernel is identically zero because
# the product-limit estimator is then linear in the empirical distribution.
KM_second_order_projection <- function(X, Delta, tau, aF, aR) {
  n <- length(X)
  if (any(Delta == 1 & X >= tau))
    stop("Recode events at or after tau as reaching the horizon (Delta = 0)")
  if (max(X) < tau) stop("Follow-up ends before tau")
  p <- ncol(aF)
  # Complete data: S is linear in the empirical distribution, so h1 is exactly 0.
  if (!any(Delta == 0 & X < tau)) return(matrix(0, n, p))
  u <- sort(unique(X[Delta == 1]))
  m <- length(u)
  if (!m) return(matrix(0, n, p))
  Y <- outer(X, u, ">=") * 1
  dN <- outer(X, u, "==") * (Delta == 1)
  H <- colMeans(Y)
  dL <- colMeans(dN) / H
  q <- 1 - dL                       # positive: someone is still at risk at tau
  S <- cumprod(q)
  b <- sweep(dN - sweep(Y, 2, dL, "*"), 2, H * q, "/")
  c0 <- sweep(sweep(Y, 2, H, "-"), 2, H, "/")
  B <- row_cumsum(b)
  width <- diff(c(u, tau))          # S'' is zero before the first event time

  # n^-1 sum_i a_i S''(O_i, O_j; u_k) for all j and k
  project <- function(a) {
    bbar <- colMeans(a * b)
    cbar <- colMeans(a * c0)
    K <- sweep(B, 2, cumsum(bbar), "*") +
      row_cumsum(sweep(c0 - b, 2, bbar, "*") + sweep(b, 2, cbar, "*"))
    sweep(K, 2, S, "*")
  }
  out <- matrix(0, n, p)
  for (k in seq_len(p))
    out[, k] <- -project(aF[, k])[, m] - as.numeric(project(aR[, k]) %*% width)
  out
}

# PO_moment_IF_at_beta()
# Input: beta, design matrix Z, observed (X, Delta), tau, the pseudo-values
# actually used in the fit, and the fixed strata they were computed in
# (NULL = pooled).
# Output: list with the plug-in moment, the projection h1 and their sum.
#
# Within a fixed stratum g the pseudo-values use only that stratum, so
#   h1(O_j) = n_g^-1 sum_{i in g} Z_i {F''_g(O_i, O_j) - mu_i R''_g(O_i, O_j)},
# with no extra n_g / n factor because the moment itself averages over all n.
#
# No separate Kaplan-Meier nuisance term is added: the first-order effect of the
# KM estimate is already in the pseudo-values. h1 is the second-order effect.
PO_moment_IF_at_beta <- function(beta, Z, X, Delta, tau, po, strata = NULL) {
  Z <- as.matrix(Z)
  n <- nrow(Z)
  if (length(X) != n || length(Delta) != n || length(po$F) != n || length(po$R) != n)
    stop("PO influence inputs have incompatible dimensions")
  if (is.null(strata)) strata <- rep(1L, n)
  if (length(strata) != n) stop("strata must have one entry per subject")
  mu <- as.numeric(exp(pmin(Z %*% beta, 20)))
  h1 <- matrix(0, n, ncol(Z), dimnames = list(NULL, colnames(Z)))
  for (g in unique(strata)) {
    idx <- which(strata == g)
    Zg <- Z[idx, , drop = FALSE]
    h1[idx, ] <- KM_second_order_projection(X[idx], Delta[idx], tau, Zg, Zg * mu[idx])
  }
  plug_in <- moment_PO(beta, Z, po)
  list(plug_in = plug_in, h1 = h1, total = plug_in + h1)
}

# PO_corrected_se()
# Same bread as fit_PO_with_se(), with the full influence contributions as meat.
PO_corrected_se <- function(beta, Z, po, psi_PO) {
  mu <- as.numeric(exp(pmin(Z %*% beta, 20)))
  A <- -crossprod(Z, Z * (mu * po$R)) / nrow(Z)
  sandwich_just_identified(psi_PO, A)
}

# GMM_variance()
# Input: a fitted raw-scale beta from fit_GMM_AHCox_with_se(), the inputs and
# starting value of that fit, and n x p influence contributions for each block
# on the ORIGINAL covariate scale, evaluated at beta.
# Output: list(se_working, se_corrected, V_corrected).
#
# The objective is defined on centred covariates Zc = Z L with each of the 2p
# moment columns divided by its SD at the start. A moment contribution
# Z_i r_i maps to Z_i r_i L, so both influence blocks are multiplied by L and
# then by the same scales, in the order AH, PO. Bread, weighting and the map back
# to raw coefficients are those of fit_GMM_AHCox_with_se(). Stacking before the
# cross-product keeps the AH-PO covariance. se_working is recomputed here only so
# that it can be checked against the value stored in the fit.
GMM_variance <- function(beta, Z, po, ipcw, start, psi_AH, psi_PO) {
  n <- nrow(Z)
  L <- centering_matrix(Z)
  Zc <- Z %*% L
  to_centred <- function(b) c(b[1] - sum(L[1, -1] * b[-1]), b[-1])
  build <- function(b) cbind(moment_AHCox(b, Zc, ipcw), moment_PO(b, Zc, po))
  s <- standardize_moment(build(to_centred(as.numeric(start))))$scale
  b <- to_centred(as.numeric(beta))
  D <- numerical_jacobian(function(x) colMeans(build(x)) / s, b)
  A <- L %*% solve(crossprod(D), t(D))
  covariance <- function(M) {
    M <- scale(sweep(M, 2, s, "/"), center = TRUE, scale = FALSE)
    A %*% (crossprod(M) / n) %*% t(A) / n
  }
  V <- covariance(cbind(psi_AH %*% L, psi_PO %*% L))
  list(se_working = sqrt(diag(covariance(build(b)))), se_corrected = sqrt(diag(V)),
       V_corrected = V)
}

# AH_working_se()
# Sandwich for a standalone AH fit with the censoring weights treated as fixed.
# ahreg() already reports the nuisance-adjusted SE, so this is the only source of
# an unadjusted SE for AH-Cox and AH-Ind.
AH_working_se <- function(beta, Z, ipcw) {
  mu <- as.numeric(exp(pmin(Z %*% beta, 20)))
  A <- -crossprod(Z, Z * (ipcw$weight * mu * ipcw$time_tau)) / nrow(Z)
  sandwich_just_identified(moment_AHCox(beta, Z, ipcw), A)
}

# corrected_se()
# Convenience wrapper: corrected SEs for one PO construction, alone and stacked.
# time/status are the inputs given to ahreg(); ah is the safe_ahreg_call() result;
# beta_PO and beta_GMM may be NULL when that fit is unavailable. status must mark
# only events strictly before tau. strata are the groups in which the
# pseudo-values were computed. With strata_estimated = TRUE (the QC methods) they
# are still treated as fixed, and the result is labelled as an approximation
# unless there is no censoring before tau, when no strata were estimated.
# Output: list(type, PO, GMM, GMM_working, PO_error, GMM_error). The two SEs are
# computed independently, so a failure of one leaves the other in place.
corrected_se <- function(Z, time, status, tau, po, ah, ipcw, beta_PO = NULL, beta_GMM = NULL,
                         covariates4cens = NULL, strata = NULL, strata_estimated = FALSE) {
  X <- pmin(time, tau)
  censored <- any(censor_event(time, status, tau) == 1L)
  out <- list(type = if (strata_estimated && censored) "corrected_fixed_strata_approx" else "corrected")
  if (!is.null(beta_PO)) {
    v <- attempt(list(se = PO_corrected_se(beta_PO, Z, po,
      PO_moment_IF_at_beta(beta_PO, Z, X, status, tau, po, strata)$total)))
    out$PO <- v$se
    out$PO_error <- v$error
  }
  if (!is.null(beta_GMM)) {
    v <- attempt(corrected_se_GMM(Z, time, status, tau, po, ah, ipcw, beta_GMM,
                                  covariates4cens, strata))
    out$GMM <- v$se_corrected
    out$GMM_working <- v$se_working
    out$GMM_error <- v$error
  }
  out
}

corrected_se_GMM <- function(Z, time, status, tau, po, ah, ipcw, beta_GMM, covariates4cens, strata) {
  psi_PO <- PO_moment_IF_at_beta(beta_GMM, Z, pmin(time, tau), status, tau, po, strata)$total
  # ahreg() returns only the last stratum's KM object, so take the weights from ipcw.
  censor_fit <- if (is.null(covariates4cens)) list(ipcw = ipcw$weight) else
    ah$fit$ipcw_information
  psi_AH <- AH_moment_IF_at_beta(beta_GMM, Z, time, status, tau, censor_fit, covariates4cens)
  GMM_variance(beta_GMM, Z, po, ipcw, ah$beta, psi_AH, psi_PO)
}

# variance_scope()
# What stands behind the adjusted SE of a simulation estimator under a censoring
# setting: "covered" (the theory applies), "stress test" (a moment condition or
# the censoring model is violated, so the formula is only evaluated empirically),
# "fixed-strata approximation" (QC methods with estimated strata), or
# "fixed-strata approximation, stress test" when both hold: GMM-POGS-QC with the
# misspecified AH-Cox moment, and both QC methods under covariate_dependent.
# AH-Cox is linear in log bilirubin, so it is misspecified under the threshold
# rule of group_specific censoring; no PO construction is valid in general under
# covariate_dependent censoring. A GMM fit needs both of its moments to be valid.
variance_scope <- function(estimator, censoring) {
  covered <- list(
    "PO-only" = c("none", "independent"),
    "PO_group_specific" = c("none", "independent", "group_specific"),
    "PO_group_specific_quantileCensoring" = "none",
    "AH-Cox-only" = c("none", "independent", "covariate_dependent"),
    "Stacked-GMM-AH-Cox" = c("none", "independent"),
    "Stacked-GMM-POGS-AH-Cox" = c("none", "independent"),
    "Stacked-GMM-POGS-quantileCensoring-AH-Cox" = "none")
  if (is.null(covered[[estimator]])) return("not defined")
  if (censoring %in% covered[[estimator]]) return("covered")
  if (!grepl("quantileCensoring", estimator)) return("stress test")
  if (censoring == "covariate_dependent" || (censoring == "group_specific" && grepl("GMM", estimator)))
    return("fixed-strata approximation, stress test")
  "fixed-strata approximation"
}

# bootstrap_wald()
# Wald interval and two-sided P value on the log-coefficient scale from a
# bootstrap SE. Limits are returned on the exponentiated scale.
bootstrap_wald <- function(beta, se, conf_level = 0.95) {
  se[!is.finite(se) | se <= 0] <- NA_real_
  z <- qnorm(1 - (1 - conf_level) / 2)
  data.frame(Lower = exp(beta - z * se), Upper = exp(beta + z * se),
             P_value = 2 * pnorm(-abs(beta / se)))
}
