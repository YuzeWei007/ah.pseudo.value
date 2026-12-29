# ============================================================
# utility.R
# Utility functions for PO-only / AH-Cox-only / Stacked-GMM-AH-Cox simulation
#
# sim-reprod/main.R loads required packages and then sources this file.
# ============================================================

# kmcens2()
# Input: time is the observed time vector, status is the event
# indicator vector, and tau is an optional truncation time.
# Output: A list containing Kaplan-Meier censoring survival estimates,
# Nelson-Aalen increments, distinct time points, censoring-related
# influence quantities, empirical distribution quantities, and IPCW
# weights.
# This function estimates the censoring distribution using Kaplan-Meier
# methods and constructs inverse probability of censoring weights
# needed for later weighted estimating equations.

kmcens2 <- function(time, status, tau = NULL) {
  if (is.null(tau)) tau <- max(time)

  distinct <- unique(sort(c(time, tau)))
  t <- length(distinct)
  n <- length(time)

  surv <- rep(0, t)
  nel.wk <- rep(0, t)
  nelson <- rep(0, t)

  yi <- sum(as.numeric(time >= distinct[1]))
  di <- sum(as.numeric(time == distinct[1] & status == 0))
  surv[1] <- 1 * (1 - di / yi)
  nel.wk[1] <- di / yi

  for (i in 2:t) {
    yi <- sum(as.numeric(time >= distinct[i]))
    di <- sum(as.numeric(time == distinct[i] & status == 0))
    surv[i] <- surv[i - 1] * (1 - di / yi)
    nel.wk[i] <- di / yi
  }

  surv[2:t] <- surv[1:(t - 1)]
  surv[1] <- 1
  nel.wk[2:t] <- nel.wk[1:(t - 1)]
  nel.wk[1] <- 0

  nelson <- cumsum(nel.wk)

  pi_0 <- rep(0, t)
  pi_X <- rep(0, t)
  pi_T <- rep(0, t)
  Fn <- rep(0, t)

  for (i in 1:t) {
    yi <- as.numeric(time >= distinct[i])
    ni <- as.numeric(time <= distinct[i] & status == 1)
    pi_0[i] <- mean(yi)
    pi_X[i] <- mean(yi) * surv[i]
    pi_T[i] <- mean(yi) / surv[i]
    Fn[i] <- mean(ni)
  }

  Mi <- matrix(0, n, t)
  wk1 <- matrix(0, n, t)
  wk2 <- matrix(0, n, t)

  for (j in 1:t) {
    wk1[, j] <- as.numeric(time <= distinct[j] & status == 0)
    wk2[, j] <- as.numeric(time >= distinct[j])
  }

  for (k in 1:n) {
    Mi[k, ] <- wk1[k, ] - wk2[k, ] * nelson
  }

  psii <- matrix(0, n, t)
  wk1 <- matrix(0, n, t)
  wk2 <- matrix(0, n, t)

  for (j in 1:t) {
    wk1[, j] <- as.numeric(time == distinct[j] & status == 0)
    wk2[, j] <- as.numeric(time >= distinct[j])
  }

  for (i in 1:n) {
    psii[i, ] <- (
      cumsum(wk1[i, ] / pi_0) -
        cumsum(nel.wk * wk2[i, ] / pi_0)
    ) * surv
  }

  ghat.tau <- surv[distinct == tau]

  ghat.x <- rep(0, n)
  for (i in 1:n) {
    ghat.x[i] <- surv[distinct == time[i]]
  }
  ghat.x[is.na(ghat.x)] <- 0

  pit <- rep(0, n)
  pit[time >= tau] <- ghat.tau
  pit[time <= tau & status == 1] <- ghat.x[time <= tau & status == 1]

  vit <- as.numeric(time < tau) * status + as.numeric(time >= tau)

  ipcw <- rep(0, n)
  ipcw[vit == 1] <- 1 / pit[vit == 1]

  list(
    surv = surv,
    nelson = nelson,
    distinct = distinct,
    pi_0 = pi_0,
    pi_X = pi_X,
    pi_T = pi_T,
    Mi = Mi,
    psii = psii,
    Fn = Fn,
    ipcw = ipcw
  )
}

# Load the two unmodified November attachments.
source(file.path(project_dir, "R", "fun-cox1-20261126.R"), local = TRUE)
source(file.path(project_dir, "R", "fun-ahreg-20261126.R"), local = TRUE)

# prepare_pbc_pool()
# Input: This function takes no explicit input.
# Output: A list containing the cleaned PBC data set and a raw
# covariate matrix.
# This function loads the PBC data from the survival package, removes
# incomplete observations, converts age to years if needed, creates
# log bilirubin, and prepares covariates for simulation sampling.

prepare_pbc_pool <- function() {
  data(pbc, package = "survival")

  pbc_clean <- pbc[!is.na(pbc$trt), ]
  pbc_clean <- pbc_clean[
    complete.cases(pbc_clean[, c("age", "bili", "albumin")]),
  ]

  if (max(pbc_clean$age, na.rm = TRUE) > 120) {
    pbc_clean$age <- pbc_clean$age / 365.25
  }

  pbc_clean$log_bili <- log(pbc_clean$bili)

  cov_raw <- as.matrix(pbc_clean[, c("age", "log_bili", "albumin")])

  list(
    data = pbc_clean,
    cov_raw = cov_raw
  )
}

# weibull_AH()
# Input: scale is the Weibull scale parameter, shape is the Weibull
# shape parameter, and tau is the truncation time.
# Output: The average hazard target value F(tau) / RMST(tau)
# under a Weibull survival distribution.
# This function computes the Weibull failure probability by tau, the
# Weibull RMST up to tau, and returns their ratio.

weibull_AH <- function(scale, shape, tau) {
  S_tau <- exp(- (tau / scale)^shape)
  F_tau <- 1 - S_tau

  R_tau <- integrate(
    f = function(u) exp(- (u / scale)^shape),
    lower = 0,
    upper = tau,
    subdivisions = 100L,
    rel.tol = 1e-8
  )$value

  F_tau / R_tau
}

# solve_weibull_scale()
# Input: eta is the desired average hazard value, shape is the
# Weibull shape parameter, and tau is the truncation time.
# Output: The Weibull scale parameter that makes F(tau) / RMST(tau)
# equal to eta, or NA if the value cannot be solved.
# This function solves for the subject-specific Weibull scale parameter
# using root finding.
solve_weibull_scale <- function(eta, shape, tau) {
  if (!is.finite(eta) || eta <= 0) return(NA_real_)

  if (abs(shape - 1) < 1e-12) {
    return(1 / eta)
  }

  f <- function(scale) weibull_AH(scale, shape, tau) - eta

  out <- try(
    uniroot(f, lower = 1e-6, upper = 1e6, extendInt = "yes", tol = 1e-8),
    silent = TRUE
  )

  if (inherits(out, "try-error")) return(NA_real_)

  out$root
}

# gen_data_uno()
# Input: n is the sample size, beta is the true coefficient vector,
# tau is the truncation time, pbc_pool is the prepared PBC sampling
# pool, shape is the Weibull shape parameter, and censoring specifies
# the censoring mechanism.
# Output: A list containing the design matrix Z, observed time X,
# event indicator Delta, true event time T, censoring time C,
# covariates, group indicator, and censoring-rate summaries.
# This function generates one simulated survival data set using PBC
# covariates, a Weibull event-time model, and one of several censoring
# mechanisms.
gen_data_uno <- function(n, beta, tau, pbc_pool,
                         shape = 1.0,
                         censoring = c(
                           "none",
                           "independent",
                           "group_specific",
                           "covariate_dependent"
                         )) {
  censoring <- match.arg(censoring)

  idx <- sample(seq_len(nrow(pbc_pool$cov_raw)), n, replace = TRUE)

  covariates <- pbc_pool$data[idx, c("age", "bili", "log_bili", "albumin")]

  Z <- as.matrix(cbind(
    Intercept = 1,
    Age = covariates$age,
    LogBili = covariates$log_bili,
    Albumin = covariates$albumin
  ))

  eta <- as.numeric(exp(pmin(Z %*% beta, 20)))

  # The sampled rows come from a finite pool. Solve each identical problem once per setting.
  scale_T <- if (is.null(pbc_pool$scale_T)) {
    vapply(eta, solve_weibull_scale, numeric(1), shape = shape, tau = tau)
  } else pbc_pool$scale_T[idx]

  if (any(!is.finite(scale_T))) {
    stop("Failed to solve Weibull scale for at least one subject.")
  }

  T_event <- rweibull(n, shape = shape, scale = scale_T)

  if (censoring == "none") {
    C_potential <- rep(Inf, n)
  }

  if (censoring == "independent") {
    rate_c <- -log(0.50) / tau
    C_potential <- rexp(n, rate = rate_c)
  }

  if (censoring == "group_specific") {
    high_bili <- covariates$bili > 1.35
    scale_C <- ifelse(high_bili, 19.61, 5.83)
    C_potential <- rexp(n, rate = 1 / scale_C)
  }

  if (censoring == "covariate_dependent") {
    scale_C <- exp(
      1.4386 +
        0.0151 * covariates$age +
        0.2120 * covariates$log_bili
    )
    C_potential <- rexp(n, rate = 1 / scale_C)
  }

  X <- pmin(T_event, C_potential, tau)

  Delta <- as.numeric(T_event <= C_potential & T_event < tau)

  gs_group <- as.integer(covariates$bili > 1.35)

  list(
    Z = Z,
    X = X,
    Delta = Delta,
    T = T_event,
    C = C_potential,
    covariates = covariates,
    gs_group = gs_group,
    observed_random_censor_rate = mean(Delta == 0 & X < tau),
    potential_censor_rate_at_tau = mean(C_potential <= tau),
    total_censor_rate = mean(Delta == 0)
  )
}

# get_PO()
# Input: X is the observed time vector, Delta is the event indicator
# vector, and tau is the truncation time.
# Output: A list containing pseudo-observations for F(tau) and RMST,
# with failures propagated to the per-method log.
# This function computes pseudo-observations for failure probability
# and restricted mean survival time using the pseudo package.

get_PO <- function(X, Delta, tau) {
  out <- try({
    S_obj <- pseudosurv(X, Delta, tmax = tau)
    S_df <- as.data.frame(S_obj)
    S_hat <- as.numeric(unlist(S_df[, ncol(S_df)]))

    F_hat <- 1 - S_hat
    R_hat <- as.numeric(unlist(pseudomean(X, Delta, tmax = tau)))

    list(F = F_hat, R = R_hat)
  }, silent = TRUE)

  if (inherits(out, "try-error")) stop(conditionMessage(attr(out, "condition")))
  if (any(!is.finite(out$F)) || any(!is.finite(out$R))) stop("Nonfinite pseudo-values")

  out
}

get_PO_group_specific <- function(X, Delta, tau, group) {

  # Input:
  # X is the observed follow-up time.
  # Delta is the event indicator, where 1 means event and 0 means censored.
  # tau is the fixed evaluation time.
  # group is a categorical censoring group indicator.
  #
  # Output:
  # A list with two length-n vectors:
  # F = group-specific pseudo-observations for F(tau).
  # R = group-specific pseudo-observations for RMST(tau).
  #
  # Purpose:
  # This function computes pseudo-observations within censoring groups.
  # It is used when censoring may differ across discrete groups.

  n <- length(X)

  if (length(Delta) != n || length(group) != n) {
    stop("X, Delta, and group must have the same length.")
  }

  if (length(unique(group)) == 1L) return(get_PO(X, Delta, tau))
  if (any(tapply(Delta == 1 & X < tau, group, sum) == 0))
    stop("No observed event before tau in a stratum (eventglm unsupported)")
  if (any(tapply(X, group, max) < tau))
    stop("Follow-up ends before tau in a stratum")
  df <- data.frame(
    X = X,
    Delta = Delta,
    group = factor(group)
  )

  out <- try({

    F_hat <- eventglm::pseudo_stratified(
      formula = survival::Surv(X, Delta) ~ 1,
      time = tau,
      cause = 1,
      data = df,
      type = "cuminc",
      formula.censoring = ~ group
    )

    R_hat <- eventglm::pseudo_stratified(
      formula = survival::Surv(X, Delta) ~ 1,
      time = tau,
      cause = 1,
      data = df,
      type = "rmean",
      formula.censoring = ~ group
    )

    list(
      F = as.numeric(F_hat),
      R = as.numeric(R_hat)
    )

  }, silent = TRUE)

  if (inherits(out, "try-error")) stop(conditionMessage(attr(out, "condition")))

  if (length(out$F) != n || length(out$R) != n) stop("Unexpected pseudo-value length")

  if (any(!is.finite(out$F)) || any(!is.finite(out$R))) stop("Nonfinite pseudo-values")

  out
}

# get_PO_covariate_dependent()
# Input:
# X is the observed follow-up time.
# Delta is the event indicator, where 1 means event and 0 means censored.
# tau is the fixed evaluation time.
# covariates4cens is a matrix or data frame of covariates used for the
# censoring Cox model.
#
# Output:
# A list with two length-n vectors:
# F = Cox-IPCW pseudo-observations for F(tau).
# R = Cox-IPCW pseudo-observations for RMST(tau).
#
# Purpose:
# This function computes pseudo-observations when censoring may depend
# on covariates. It uses eventglm::pseudo_coxph(), which estimates the
# censoring distribution with a Cox proportional hazards model and then
# constructs IPCW pseudo-observations.

get_PO_covariate_dependent <- function(X,
                                       Delta,
                                       tau,
                                       covariates4cens,
                                       ipcw.method = "hajek") {

  n <- length(X)

  covariates4cens <- as.data.frame(covariates4cens)

  if (length(Delta) != n || nrow(covariates4cens) != n) {
    stop("X, Delta, and covariates4cens must have compatible dimensions.")
  }

  if (is.null(colnames(covariates4cens))) {
    colnames(covariates4cens) <- paste0("cens_cov", seq_len(ncol(covariates4cens)))
  }

  df <- data.frame(
    X = X,
    Delta = Delta,
    covariates4cens
  )

  cens_vars <- colnames(covariates4cens)

  formula_cens <- as.formula(
    paste("~", paste(cens_vars, collapse = " + "))
  )

  out <- try({

    F_hat <- eventglm::pseudo_coxph(
      formula = survival::Surv(X, Delta) ~ 1,
      time = tau,
      cause = 1,
      data = df,
      type = "cuminc",
      formula.censoring = formula_cens,
      ipcw.method = ipcw.method
    )

    R_hat <- eventglm::pseudo_coxph(
      formula = survival::Surv(X, Delta) ~ 1,
      time = tau,
      cause = 1,
      data = df,
      type = "rmean",
      formula.censoring = formula_cens,
      ipcw.method = ipcw.method
    )

    list(
      F = as.numeric(F_hat),
      R = as.numeric(R_hat)
    )

  }, silent = TRUE)

  if (inherits(out, "try-error")) stop(conditionMessage(attr(out, "condition")))

  if (length(out$F) != n || length(out$R) != n) stop("Unexpected pseudo-value length")

  if (any(!is.finite(out$F)) || any(!is.finite(out$R))) stop("Nonfinite pseudo-values")

  out
}

# make_ah_covariates()
# Input: dat is a simulated data object containing a covariates data
# frame.
# Output: A covariate matrix containing age, log bilirubin, and albumin.
# This function extracts and formats the covariates used in the
# average hazard regression model.

make_ah_covariates <- function(dat) {
  covariates <- as.matrix(dat$covariates[, c("age", "log_bili", "albumin")])
  colnames(covariates) <- c("age", "log_bilirubin", "albumin")
  covariates
}

# make_cens_covariates()
# Input: dat is a simulated data object containing a covariates data
# frame.
# Output: A covariate matrix containing age and log bilirubin.
# This function extracts and formats the covariates used in the
# covariate-dependent censoring model.

make_cens_covariates <- function(dat) {
  covariates4cens <- as.matrix(dat$covariates[, c("age", "log_bili")])
  colnames(covariates4cens) <- c("age", "log_bilirubin")
  covariates4cens
}

# No random censoring => pooled construction. Keep equal scores together.
censor_event <- function(time, status, tau) as.integer(time < tau & status == 0)

risk_groups <- function(lp, n_groups = 4L) {
  if (!all(is.finite(lp))) stop("Nonfinite censoring scores")
  breaks <- unique(as.numeric(quantile(lp, seq(0, 1, length.out = n_groups + 1))))
  if (length(breaks) < 2L) return(rep(1L, length(lp)))
  as.integer(factor(cut(lp, breaks, include.lowest = TRUE, labels = FALSE)))
}

checked_cox <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("converg|infinite|singular|iterations", conditionMessage(w), ignore.case = TRUE))
      stop(conditionMessage(w), call. = FALSE)
  })
}

qc_strata <- function(time, status, tau, W, n_groups = 4L) {
  cens <- censor_event(time, status, tau)
  if (!any(cens)) return(rep(1L, length(time)))
  df <- data.frame(follow = pmin(time, tau), cens = cens, W)
  fit <- checked_cox(survival::coxph(survival::Surv(follow, cens) ~ ., data = df,
                                     na.action = na.fail, singular.ok = FALSE))
  risk_groups(fit$linear.predictors, n_groups)
}

make_censoring_lp_quantile_group <- function(dat, tau, n_groups = 4L) {
  qc_strata(dat$X, dat$Delta, tau, make_cens_covariates(dat), n_groups)
}

check_ah <- function(fit, p) {
  info <- fit$convergence_information
  # The 20261126 routine writes convergence = 0 unconditionally.
  qq <- tail(info$qq, 1)
  if (!isTRUE(info$convergence == 0) || length(qq) != 1L || !is.finite(qq) || qq > 1e-15)
    stop("AH Newton iterations failed convergence check")
  beta <- as.numeric(fit$beta)
  if (length(beta) != p || is_bad_beta(beta)) stop("AH invalid raw coefficients")
  se <- as.numeric(fit$result$SE)
  if (length(se) != p) se <- rep(NA_real_, p)
  list(fit = fit, beta = beta, se = se)
}

safe_ahreg_call <- function(time, status, covariates, tau, covariates4cens = NULL,
                            strata = NULL) {
  if (!is.null(strata) && !is.null(covariates4cens))
    stop("Cannot specify both strata and covariates4cens")
  if (any(!is.finite(covariates))) stop("AH requires finite covariates")
  fit <- checked_cox(ahreg(time, status, covariates, tau = tau, strata = strata,
                           covariates4cens = covariates4cens))
  check_ah(fit, ncol(covariates) + 1L)
}

fit_AHCox_uno_with_ipcw <- function(dat, tau) {
  W <- if (any(censor_event(dat$X, dat$Delta, tau) == 1L)) make_cens_covariates(dat)
  out <- safe_ahreg_call(dat$X, dat$Delta, make_ah_covariates(dat), tau, W)
  w <- as.numeric(out$fit$ipcw_information$ipcw)
  if (length(w) != length(dat$X) || any(!is.finite(w))) stop("Invalid IPCW weights")
  ipcw <- list(weight = w, event_tau = as.numeric(dat$X < tau & dat$Delta == 1),
               time_tau = pmin(dat$X, tau))
  list(beta = out$beta, se = out$se, ipcw = ipcw, fit = out$fit)
}

# moment_PO()
# Input: beta is a coefficient vector, Z is the design matrix, and po
# contains pseudo-observations for F(tau) and RMST.
# Output: A matrix of PO estimating-equation contributions, one row
# per subject and one column per parameter.
# This function builds the pseudo-observation moment condition based
# on the residual F - exp(Z beta) * RMST.

moment_PO <- function(beta, Z, po) {
  mu <- as.numeric(exp(pmin(Z %*% beta, 20)))
  residual <- as.numeric(po$F - mu * po$R)
  Z * matrix(residual, nrow = nrow(Z), ncol = ncol(Z))
}

# moment_AHCox()
# Input: beta is a coefficient vector, Z is the design matrix, and
# ipcw contains IPCW weights, event indicators by tau, and observed
# time up to tau.
# Output: A matrix of AH-Cox estimating-equation contributions, one
# row per subject and one column per parameter.
# This function builds the IPCW AH-Cox moment condition based on the
# residual event_tau - exp(Z beta) * time_tau.
moment_AHCox <- function(beta, Z, ipcw) {
  mu <- as.numeric(exp(pmin(Z %*% beta, 20)))
  residual <- ipcw$weight * (ipcw$event_tau - mu * ipcw$time_tau)
  Z * matrix(residual, nrow = nrow(Z), ncol = ncol(Z))
}

# standardize_moment()
# Input: M is a moment matrix, and s is an optional vector of scaling
# constants.
# Output: A list containing the standardized moment matrix and the
# scale vector used for standardization.
# This function divides each moment column by its standard deviation
# so that different moment equations are put on comparable scales.

standardize_moment <- function(M, s = NULL) {
  if (is.null(s)) {
    s <- apply(M, 2, sd)
    s[!is.finite(s) | s < 1e-6] <- 1
  }

  list(
    M = sweep(M, 2, s, "/"),
    scale = s
  )
}

# is_bad_beta()
# Input: b is a coefficient vector, and limit is the maximum allowed
# absolute coefficient size.
# Output: TRUE if beta contains non-finite values or coefficients
# larger than the limit; otherwise FALSE.
# This helper function checks whether an estimated coefficient vector
# is numerically invalid or too extreme.
is_bad_beta <- function(b, limit = 20) {
  any(!is.finite(b)) || any(abs(b) > limit)
}

solve_root_safe <- function(fun, start, tol = 1e-6) {
  fit <- rootSolve::multiroot(fun, start = start, maxiter = 100, ctol = 1e-10, atol = 1e-10)
  b <- as.numeric(fit$root)
  if (length(b) != length(start) || is_bad_beta(b)) stop("PO invalid raw coefficients")
  residual <- max(abs(fun(b)))
  if (!is.finite(residual) || residual > tol) stop("PO residual above tolerance: ", residual)
  b
}

# sandwich_just_identified()
# Input: M is a matrix of subject-level moment contributions, and A
# is the derivative matrix of the estimating equation.
# Output: A vector of sandwich standard errors.
# This function computes standard errors for a just-identified
# estimating equation using the sandwich variance formula.

sandwich_just_identified <- function(M, A) {
  n <- nrow(M)

  B <- crossprod(scale(M, center = TRUE, scale = FALSE)) / n

  A_inv <- try(solve(A), silent = TRUE)
  if (inherits(A_inv, "try-error")) {
    stop("Singular PO sandwich derivative")
  }

  V <- A_inv %*% B %*% t(A_inv) / n
  se <- sqrt(diag(V))

  se[!is.finite(se)] <- NA_real_
  se
}

# fit_PO_with_se()
# Input: Z is the design matrix, po contains pseudo-observations, and
# start is the starting coefficient vector.
# Output: A list containing PO-only coefficient estimates and standard
# errors.
# This function fits the PO-only estimator by solving the
# pseudo-observation estimating equation and then computes sandwich
# standard errors.
fit_PO_with_se <- function(Z, po, start) {
  if (is.null(po)) stop("Missing PO input")

  f <- function(b) colMeans(moment_PO(b, Z, po))

  b <- solve_root_safe(f, start)



  mu <- as.numeric(exp(pmin(Z %*% b, 20)))

  A <- -t(Z) %*% (Z * as.numeric(mu * po$R)) / nrow(Z)

  M <- moment_PO(b, Z, po)
  tryCatch(list(beta = b, se = sandwich_just_identified(M, A)),
    error = function(e) list(beta = b, se = rep(NA_real_, ncol(Z)), se_reason = conditionMessage(e)))
}

numerical_jacobian <- function(fun, b, eps = 1e-5) {
  g0 <- fun(b)
  q <- length(g0)
  p <- length(b)

  J <- matrix(NA_real_, nrow = q, ncol = p)

  for (j in seq_len(p)) {
    step <- eps * max(abs(b[j]), 1)

    b_plus <- b
    b_minus <- b

    b_plus[j] <- b_plus[j] + step
    b_minus[j] <- b_minus[j] - step

    g_plus <- fun(b_plus)
    g_minus <- fun(b_minus)

    J[, j] <- (g_plus - g_minus) / (2 * step)
  }

  J
}

centering_matrix <- function(Z) {
  L <- diag(ncol(Z))
  L[1, -1] <- -colMeans(Z[, -1, drop = FALSE])
  L
}

# Shared one-step estimator. Only raw coefficients are subject to the magnitude check.
fit_GMM_AHCox_with_se <- function(Z, po, ipcw, start) {
  if (is.null(po) || is.null(ipcw)) stop("Missing PO or AH input")
  p <- ncol(Z)
  L <- centering_matrix(Z)
  Zc <- Z %*% L
  start_c <- as.numeric(start)
  start_c[1] <- start_c[1] + sum(-L[1, -1] * start[-1])
  build <- function(b) cbind(moment_AHCox(b, Zc, ipcw), moment_PO(b, Zc, po))
  s <- standardize_moment(build(start_c))$scale
  g <- function(b) colMeans(build(b)) / s
  objective <- function(b) sum(g(b)^2)
  opt <- optim(start_c, objective, method = "BFGS",
               control = list(maxit = 1000, reltol = 1e-10))
  if (!isTRUE(opt$convergence == 0) || !is.finite(opt$value))
    stop("BFGS failed, code ", opt$convergence)
  raw <- as.numeric(L %*% opt$par)
  if (is_bad_beta(raw)) stop("GMM invalid raw coefficients")

  # Working sandwich, not a nuisance-adjusted iid representation.
  tryCatch({
    D <- numerical_jacobian(g, opt$par)
    M <- sweep(build(opt$par), 2, s, "/")
    S <- crossprod(scale(M, center = TRUE, scale = FALSE)) / nrow(Z)
    A <- L %*% solve(crossprod(D), t(D))
    list(beta = raw, se = sqrt(diag(A %*% S %*% t(A)) / nrow(Z)))
  }, error = function(e) list(beta = raw, se = rep(NA_real_, p),
                               se_reason = conditionMessage(e)))
}

# Only the data generator and the summary receive the true coefficients.
attempt <- function(expr) {
  tryCatch(expr, error = function(e) list(error = conditionMessage(e)))
}

# correct_se = TRUE (needs R/variance_correction.R) adds to every fit, after it is
# complete: se_working, se_adjusted, se_type and, if the adjusted SE could not be
# computed, se_adjusted_reason. Estimates and `se` are the same either way, and no
# random numbers are drawn. An adjusted SE is never replaced by a working one.
# attr(, "checks") then holds the support and overflow checks of run_checks().
estimate_methods <- function(dat, tau, methods, po_cd_ipcw_method, correct_se = FALSE) {
  ah <- attempt(fit_AHCox_uno_with_ipcw(dat, tau))
  start <- if (is.null(ah$error)) ah$beta else rep(0, ncol(dat$Z))
  names(start) <- colnames(dat$Z)
  out <- list("AH-Cox-only" = list(beta = ah$beta, se = ah$se, error = ah$error))
  W <- if (any(censor_event(dat$X, dat$Delta, tau) == 1L)) make_cens_covariates(dat)
  # The same QC groups serve the pseudo-values, both SEs and the support check.
  qc_group <- if (any(grepl("quantileCensoring", methods)))
    attempt(make_censoring_lp_quantile_group(dat, tau))
  if (correct_se && is.null(ah$error)) {
    w <- attempt(list(se = AH_working_se(ah$beta, dat$Z, ah$ipcw)))
    out[["AH-Cox-only"]] <- c(out[["AH-Cox-only"]],
      list(se_working = w$se, se_reason = w$error, se_adjusted = ah$se, se_type = "corrected"))
  }
  adjust <- function(label, gmm, po, strata, strata_estimated) {
    usable <- function(m) if (length(m) && !is.null(out[[m]]) && is.null(out[[m]]$error)) out[[m]]$beta
    v <- corrected_se(dat$Z, dat$X, dat$Delta, tau, po, ah, ah$ipcw, usable(label), usable(gmm),
                      W, strata, strata_estimated)
    for (k in c("PO", "GMM")) {
      m <- if (k == "PO") label else gmm
      if (is.null(usable(m))) next
      out[[m]] <<- c(out[[m]], list(se_working = out[[m]]$se, se_adjusted = v[[k]],
        se_type = v$type, se_adjusted_reason = v[[paste0(k, "_error")]]))
    }
  }
  add_pair <- function(label, gmm, input, strata = NULL, strata_estimated = FALSE, defined = TRUE) {
    if (!any(c(label, gmm) %in% methods)) return(NULL)
    po <- attempt(input)
    if (label %in% methods) {
      out[[label]] <<- if (!is.null(po$error)) po else
        attempt(fit_PO_with_se(dat$Z, po, start))
    }
    if (length(gmm) && gmm %in% methods) {
      out[[gmm]] <<- if (!is.null(ah$error)) list(error = paste("AH input:", ah$error)) else
        if (!is.null(po$error)) po else
          attempt(fit_GMM_AHCox_with_se(dat$Z, po, ah$ipcw, start))
    }
    if (correct_se && defined && is.null(po$error)) adjust(label, gmm, po, strata, strata_estimated)
    if (correct_se && !defined && !is.null(out[[label]]) && is.null(out[[label]]$error))
      out[[label]] <<- c(out[[label]], list(se_working = out[[label]]$se,
        se_adjusted_reason = "Adjusted SE not defined for this method"))
  }
  add_pair("PO-only", "Stacked-GMM-AH-Cox", get_PO(dat$X, dat$Delta, tau))
  add_pair("PO_group_specific", "Stacked-GMM-POGS-AH-Cox",
           get_PO_group_specific(dat$X, dat$Delta, tau, dat$gs_group), dat$gs_group)
  add_pair("PO_group_specific_quantileCensoring", "Stacked-GMM-POGS-quantileCensoring-AH-Cox",
           if (is.list(qc_group)) stop(qc_group$error) else
             get_PO_group_specific(dat$X, dat$Delta, tau, qc_group), qc_group,
           strata_estimated = TRUE)
  add_pair("PO_covariate_dependent", NULL,
           get_PO_covariate_dependent(dat$X, dat$Delta, tau, make_cens_covariates(dat),
                                      po_cd_ipcw_method), defined = FALSE)
  fits <- out[methods]
  if (correct_se) attr(fits, "checks") <- run_checks(dat, tau, fits, ah$ipcw, qc_group)
  fits
}

# run_checks()
# Support and overflow checks for one data set. They only describe the fit.
#   n_risk_tau, n_risk_tau_GS, n_risk_tau_QC : subjects still at risk at tau,
#     overall and in the smallest stratum of each stratified construction;
#   max_ipcw : largest censoring weight, i.e. 1 / (smallest censoring survival used);
#   max_lp   : largest fitted linear predictor over methods. exp() is capped at 20.
check_names <- c("n_risk_tau", "n_risk_tau_GS", "n_risk_tau_QC", "max_ipcw", "max_lp")
run_checks <- function(dat, tau, fits, ipcw, qc_group) {
  at_tau <- dat$X >= tau
  smallest <- function(g) if (is.null(g) || is.list(g)) NA_real_ else min(tapply(at_tau, g, sum))
  lp <- unlist(lapply(fits, function(f) if (is.null(f$error)) max(dat$Z %*% f$beta)))
  c(n_risk_tau = sum(at_tau), n_risk_tau_GS = smallest(dat$gs_group),
    n_risk_tau_QC = smallest(qc_group),
    max_ipcw = if (is.null(ipcw)) NA_real_ else max(ipcw$weight),
    max_lp = if (length(lp)) max(lp) else NA_real_)
}

# One Weibull scale per covariate row, so that the true average hazard follows beta.
add_weibull_scales <- function(pbc_pool, beta, shape, tau) {
  eta <- as.numeric(exp(pmin(cbind(1, pbc_pool$cov_raw) %*% beta, 20)))
  pbc_pool$scale_T <- vapply(eta, solve_weibull_scale, numeric(1), shape = shape, tau = tau)
  pbc_pool
}

# With correct_se = TRUE, `se` holds the adjusted SE that the tables report, and
# se_working, se_type, status and checks are returned as well. A failed adjusted
# SE is logged with stage "SE" and left missing; "working SE" is a separate stage.
run_sim <- function(nsim, n, beta, tau, pbc_pool, shape, censoring, methods, po_cd_ipcw_method,
                    correct_se = FALSE) {
  pbc_pool <- add_weibull_scales(pbc_pool, beta, shape, tau)
  empty <- matrix(NA_real_, nsim, length(beta), dimnames = list(NULL, names(beta)))
  estimates <- errors <- setNames(rep(list(empty), length(methods)), methods)
  rates <- matrix(NA_real_, nsim, 3, dimnames = list(NULL, c("observed_random_censor_rate",
                    "potential_censor_rate_at_tau", "total_censor_rate")))
  failures <- list()
  log_failure <- function(i, m, stage, affected, reason)
    failures[[length(failures) + 1L]] <<- data.frame(Replicate = i, Estimator = m,
      Stage = stage, Parameters = paste(affected, collapse = ";"), Reason = reason)
  working <- estimates
  se_type <- status <- matrix(NA_character_, nsim, length(methods), dimnames = list(NULL, methods))
  checks <- if (correct_se) matrix(NA_real_, nsim, length(check_names),
                                   dimnames = list(NULL, check_names))
  clean_se <- function(se) {
    if (length(se) != length(beta)) se <- rep(NA_real_, length(beta))
    se[!is.finite(se) | se <= 0] <- NA_real_
    se
  }
  for (i in seq_len(nsim)) {
    dat <- attempt(gen_data_uno(n, beta, tau, pbc_pool, shape, censoring))
    if (is.null(dat$error)) {
      rates[i, ] <- unlist(dat[colnames(rates)])
      fits <- attempt(estimate_methods(dat, tau, methods, po_cd_ipcw_method, correct_se))
      if (!is.null(attr(fits, "checks"))) checks[i, ] <- attr(fits, "checks")[check_names]
    } else fits <- list(error = paste("generation:", dat$error))
    for (m in methods) {
      f <- if (!is.null(fits$error)) fits else fits[[m]]
      if (!is.null(f$error) || length(f$beta) != length(beta) || is_bad_beta(f$beta)) {
        status[i, m] <- "estimate failed"
        log_failure(i, m, "estimate", names(beta),
                    if (is.null(f$error)) "Invalid or missing coefficients" else f$error)
        next
      }
      estimates[[m]][i, ] <- f$beta
      errors[[m]][i, ] <- se <- clean_se(if (correct_se) f$se_adjusted else f$se)
      reason <- if (correct_se) f$se_adjusted_reason else f$se_reason
      status[i, m] <- if (anyNA(se)) "SE failed" else "ok"
      if (anyNA(se)) log_failure(i, m, "SE", names(beta)[is.na(se)],
                                 if (is.null(reason)) "Invalid sandwich SE" else reason)
      if (!correct_se) next
      if (!is.null(f$se_type)) se_type[i, m] <- f$se_type
      working[[m]][i, ] <- se <- clean_se(f$se_working)
      if (anyNA(se)) log_failure(i, m, "working SE", names(beta)[is.na(se)],
                                 if (is.null(f$se_reason)) "Invalid sandwich SE" else f$se_reason)
    }
  }
  out <- list(beta = estimates, se = errors, rates = rates, failures = do.call(rbind, failures))
  if (correct_se) out <- c(out, list(se_working = working, se_type = se_type, status = status,
                                     checks = checks))
  out
}

summ_one <- function(beta_mat, se_mat, beta_true, estimator, setting_row, z_crit = qnorm(.975)) {
  do.call(rbind, lapply(seq_along(beta_true), function(j) {
    b <- beta_mat[, j]
    s <- se_mat[, j]
    ok <- is.finite(b)
    valid <- ok & is.finite(s) & s > 0
    truth <- unname(beta_true[j])
    est <- if (any(ok)) mean(b[ok]) else NA_real_
    data.frame(setting_row, Estimator = estimator, Parameter = names(beta_true)[j],
      True = truth, Estimate = est, Bias = est - truth, Rel_Bias = (est - truth) / truth,
      Empirical_SD = sd(b[ok]), Mean_SE = if (any(valid)) mean(s[valid]) else NA_real_,
      Coverage = if (any(valid)) mean(abs(b[valid] - truth) <= z_crit * s[valid]) else NA_real_,
      N_est = sum(ok), N_se = sum(valid), Success = sum(valid), row.names = NULL)
  }))
}

# If the run stored adjusted SEs, Mean_SE, Coverage and N_se refer to them, and the
# columns below add the variance type, its scope and the same summaries for the
# working SE.
summ_all <- function(res, setting_row, beta_true, z_crit = qnorm(.975)) {
  do.call(rbind, lapply(names(res$beta), function(m) {
    out <- summ_one(res$beta[[m]], res$se[[m]], beta_true, m, setting_row, z_crit)
    if (is.null(res$se_working)) return(out)
    w <- summ_one(res$beta[[m]], res$se_working[[m]], beta_true, m, setting_row, z_crit)
    out$Variance_type <- paste(unique(na.omit(res$se_type[, m])), collapse = "+")
    out$Scope <- variance_scope(m, setting_row$Censoring)
    out$Mean_SE_working <- w$Mean_SE
    out$Coverage_working <- w$Coverage
    out$N_se_working <- w$N_se
    out
  }))
}

# ---- Analytic against bootstrap SE (supplementary tables) ----

# run_bootstrap_comparison()
# reps data sets, each with its own seed first_seed + 1, ..., first_seed + reps.
# Each gets the analytic SEs and the SD of the estimates over B subject-level
# resamples, in which every step is repeated: pseudo-values, estimated strata,
# censoring model, weights, starting value and moment scales.
# Output: one list per data set with coefficient x method matrices.
run_bootstrap_comparison <- function(reps, B, first_seed, n, beta, tau, pbc_pool, shape, censoring,
                                     methods, po_cd_ipcw_method, cores = 1L) {
  pool <- add_weibull_scales(pbc_pool, beta, shape, tau)
  p <- length(beta)
  collect <- function(fits, what) vapply(methods, function(m) {
    x <- if (is.null(fits$error) && is.null(fits[[m]]$error)) fits[[m]][[what]]
    if (length(x) == p && all(is.finite(x))) as.numeric(x) else rep(NA_real_, p)
  }, numeric(p))
  one <- function(r) {
    set.seed(first_seed + r)
    dat <- gen_data_uno(n, beta, tau, pool, shape, censoring)
    fits <- estimate_methods(dat, tau, methods, po_cd_ipcw_method, correct_se = TRUE)
    draws <- vapply(seq_len(B), function(b) {
      k <- sample.int(n, replace = TRUE)
      resample <- list(Z = dat$Z[k, , drop = FALSE], X = dat$X[k], Delta = dat$Delta[k],
                       covariates = dat$covariates[k, , drop = FALSE], gs_group = dat$gs_group[k])
      collect(attempt(estimate_methods(resample, tau, methods, po_cd_ipcw_method)), "beta")
    }, matrix(0, p, length(methods)))
    list(seed = first_seed + r, beta = collect(fits, "beta"), analytic = collect(fits, "se_adjusted"),
         bootstrap = apply(draws, c(1, 2), sd, na.rm = TRUE),
         boot_success = rowSums(is.finite(draws[1, , , drop = TRUE])))
  }
  res <- parallel::mclapply(seq_len(reps), function(r) attempt(one(r)), mc.cores = cores,
                            mc.preschedule = FALSE, mc.set.seed = FALSE)
  # A crashed worker loses its data set. The seed is fixed, so it can be repeated here.
  lost <- which(!vapply(res, is.list, logical(1)))
  if (length(lost)) message("Repeating data sets lost by a parallel worker: ", paste(lost, collapse = ", "))
  res[lost] <- lapply(lost, function(r) attempt(one(r)))
  for (r in seq_len(reps)) if (!is.null(res[[r]]$error)) stop("Data set ", r, ": ", res[[r]]$error)
  res
}

# summ_bootstrap()
# Every column of a row uses the same data sets: those where the method has an
# estimate, an analytic SE and a bootstrap SE.
summ_bootstrap <- function(res, setting_row, beta_true, B, z_crit = qnorm(.975)) {
  arr <- function(key) simplify2array(lapply(res, `[[`, key))   # coefficient x method x data set
  x <- lapply(c(beta = "beta", analytic = "analytic", bootstrap = "bootstrap"), arr)
  boot_success <- arr("boot_success")
  do.call(rbind, lapply(colnames(res[[1]]$beta), function(m) {
    values <- lapply(x, function(a) matrix(a[, m, ], nrow = length(beta_true)))
    ok <- lapply(values, function(v) colSums(is.finite(v)) == nrow(v))
    use <- ok$beta & ok$analytic & colSums(values$analytic > 0) %in% length(beta_true) &
      ok$bootstrap & colSums(values$bootstrap > 0) %in% length(beta_true)
    do.call(rbind, lapply(seq_along(beta_true), function(j) {
      truth <- beta_true[[j]]
      est <- values$beta[j, use]
      cover <- function(s) mean(abs(est - truth) <= z_crit * s)
      a <- values$analytic[j, use]
      b <- values$bootstrap[j, use]
      data.frame(setting_row, Estimator = m, Parameter = names(beta_true)[j], True = truth,
        N_datasets = length(res), N_est = sum(ok$beta), N_used = sum(use), Empirical_SD = sd(est),
        SE_analytic = mean(a), SE_bootstrap = mean(b),
        Ratio_analytic = mean(a) / sd(est), Ratio_bootstrap = mean(b) / sd(est),
        Coverage_analytic = cover(a), Coverage_bootstrap = cover(b),
        Analytic_vs_bootstrap = mean(a) / mean(b) - 1,
        B = B, Boot_success_rate = mean(boot_success[m, use]) / B, row.names = NULL)
    }))
  }))
}

# make_wide_table()
# Input: summary_table is the long-format simulation summary table,
# and value_col is the name of the summary column to display.
# Output: A wide-format table comparing PO-only, AH-Cox-only, and
# Stacked-GMM-AH-Cox for the chosen value column.
# This function reshapes a long summary table so that the four
# estimators appear side by side.
make_wide_table <- function(summary_table, value_col) {
  tmp <- summary_table[, c(
    "Model",
    "Weibull_shape",
    "Censoring_label",
    "Parameter",
    "Estimator",
    value_col
  )]
  
  wide <- reshape(
    tmp,
    idvar = c("Model", "Weibull_shape", "Censoring_label", "Parameter"),
    timevar = "Estimator",
    direction = "wide"
  )
  
  names(wide) <- gsub(paste0(value_col, "\\."), "", names(wide))
  
  desired_cols <- c(
    "Model",
    "Weibull_shape",
    "Censoring_label",
    "Parameter",
    "PO-only",
    "PO_group_specific",
    "PO_group_specific_quantileCensoring",
    "PO_covariate_dependent",
    "AH-Cox-only",
    "Stacked-GMM-AH-Cox",
    "Stacked-GMM-POGS-AH-Cox",
    "Stacked-GMM-POGS-quantileCensoring-AH-Cox"
  )
  
  wide <- wide[, intersect(desired_cols, names(wide))]
  
  model_order <- c("Model 1", "Model 2")
  censor_order <- c(
    "(a) no censoring",
    "(b) independent censoring",
    "(c) group-specific censoring",
    "(d) covariate-dependent censoring"
  )
  param_order <- unique(summary_table$Parameter)
  
  wide <- wide[
    order(
      match(wide$Model, model_order),
      match(wide$Censoring_label, censor_order),
      match(wide$Parameter, param_order)
    ),
  ]
  
  rownames(wide) <- NULL
  
  wide
}

# make_comparison_table()
# Input: summary_table is the long-format simulation summary table.
# Output: A comparison table containing absolute relative bias,
# empirical SD, coverage distance, and logical indicators showing
# whether GMM improves over the other estimators.
# This function reshapes the summary results and creates performance
# comparison indicators for bias, variance, and coverage.

make_comparison_table <- function(summary_table, conf_level = 0.95) {
  tmp <- summary_table
  
  tmp$Abs_Rel_Bias <- abs(tmp$Rel_Bias)
  tmp$Coverage_Distance <- abs(tmp$Coverage - conf_level)
  
  key_cols <- c("Model", "Weibull_shape", "Censoring_label", "Parameter")
  
  wide_bias <- reshape(
    tmp[, c(key_cols, "Estimator", "Abs_Rel_Bias")],
    idvar = key_cols,
    timevar = "Estimator",
    direction = "wide"
  )
  names(wide_bias) <- gsub("Abs_Rel_Bias\\.", "AbsRelBias_", names(wide_bias))
  
  wide_sd <- reshape(
    tmp[, c(key_cols, "Estimator", "Empirical_SD")],
    idvar = key_cols,
    timevar = "Estimator",
    direction = "wide"
  )
  names(wide_sd) <- gsub("Empirical_SD\\.", "SD_", names(wide_sd))
  
  wide_cov <- reshape(
    tmp[, c(key_cols, "Estimator", "Coverage_Distance")],
    idvar = key_cols,
    timevar = "Estimator",
    direction = "wide"
  )
  names(wide_cov) <- gsub("Coverage_Distance\\.", "CovDist_", names(wide_cov))
  
  out <- Reduce(
    function(x, y) merge(x, y, by = key_cols),
    list(wide_bias, wide_sd, wide_cov)
  )
  
  out$GMM_better_than_AHCox_bias <-
    out$`AbsRelBias_Stacked-GMM-AH-Cox` < out$`AbsRelBias_AH-Cox-only`
  
  out$GMM_SD_smaller_than_PO <-
    out$`SD_Stacked-GMM-AH-Cox` < out$`SD_PO-only`
  
  out$GMM_SD_smaller_than_AHCox <-
    out$`SD_Stacked-GMM-AH-Cox` < out$`SD_AH-Cox-only`
  
  out$GMM_SD_best <-
    out$GMM_SD_smaller_than_PO & out$GMM_SD_smaller_than_AHCox
  
  out$GMM_better_than_AHCox_coverage <-
    out$`CovDist_Stacked-GMM-AH-Cox` < out$`CovDist_AH-Cox-only`
  
  out
}

# make_target_check_table()
# Input: summary_table is the long-format simulation summary table,
# conf_level is the target confidence level, bias_tolerance defines
# how similar relative biases must be, and coverage_tolerance defines
# how close coverage must be to the target level.
# Output: A table containing bias, SD, coverage, and logical indicators
# for whether the estimators meet the desired target checks.
# This function checks whether the four estimators have similar bias,
# whether GMM has the smallest empirical SD, and whether coverage is
# close to the desired confidence level.
make_target_check_table <- function(summary_table,
                                    conf_level = 0.95,
                                    bias_tolerance = 0.03,
                                    coverage_tolerance = 0.03) {
  key_cols <- c("Model", "Weibull_shape", "Censoring_label", "Parameter")
  
  wide_bias <- reshape(
    summary_table[, c(key_cols, "Estimator", "Rel_Bias")],
    idvar = key_cols,
    timevar = "Estimator",
    direction = "wide"
  )
  names(wide_bias) <- gsub("Rel_Bias\\.", "Bias_", names(wide_bias))
  
  wide_sd <- reshape(
    summary_table[, c(key_cols, "Estimator", "Empirical_SD")],
    idvar = key_cols,
    timevar = "Estimator",
    direction = "wide"
  )
  names(wide_sd) <- gsub("Empirical_SD\\.", "SD_", names(wide_sd))
  
  wide_cov <- reshape(
    summary_table[, c(key_cols, "Estimator", "Coverage")],
    idvar = key_cols,
    timevar = "Estimator",
    direction = "wide"
  )
  names(wide_cov) <- gsub("Coverage\\.", "Cov_", names(wide_cov))
  
  out <- Reduce(
    function(x, y) merge(x, y, by = key_cols),
    list(wide_bias, wide_sd, wide_cov)
  )
  
  bias_cols <- c(
    "Bias_PO-only",
    "Bias_AH-Cox-only",
    "Bias_Stacked-GMM-AH-Cox"
  )
  
  out$Bias_range_abs <- apply(abs(out[, bias_cols]), 1, function(x) max(x) - min(x))
  out$Bias_similar_across_methods <- out$Bias_range_abs <= bias_tolerance
  
  out$GMM_SD_smaller_than_PO <-
    out$`SD_Stacked-GMM-AH-Cox` < out$`SD_PO-only`
  
  out$GMM_SD_smaller_than_AHCox <-
    out$`SD_Stacked-GMM-AH-Cox` < out$`SD_AH-Cox-only`
  
  out$GMM_SD_best <-
    out$GMM_SD_smaller_than_PO & out$GMM_SD_smaller_than_AHCox
  
  out$PO_cov_close_095 <-
    abs(out$`Cov_PO-only` - conf_level) <= coverage_tolerance
  
  out$AHCox_cov_close_095 <-
    abs(out$`Cov_AH-Cox-only` - conf_level) <= coverage_tolerance
  
  out$GMM_cov_close_095 <-
    abs(out$`Cov_Stacked-GMM-AH-Cox` - conf_level) <= coverage_tolerance
  
  out$All_coverage_close_095 <-
    out$PO_cov_close_095 &
    out$AHCox_cov_close_095 &
    out$GMM_cov_close_095
  
  out
}
