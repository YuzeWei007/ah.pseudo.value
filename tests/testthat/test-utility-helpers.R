# Unit tests for the small numerical helpers in R/utility.R.

test_that("vtm repeats a vector into rows", {
  m <- vtm(1:3, 4)
  expect_equal(dim(m), c(4, 3))
  expect_true(all(apply(m, 1, function(r) all(r == 1:3))))
})

test_that("is_bad_beta flags non-finite and extreme values", {
  expect_false(is_bad_beta(c(0, 1, -2)))
  expect_true(is_bad_beta(c(0, NA)))
  expect_true(is_bad_beta(c(0, Inf)))
  expect_true(is_bad_beta(c(0, 21)))
  expect_false(is_bad_beta(c(0, 21), limit = 25))
})

test_that("standardize_moment scales columns to unit SD", {
  set.seed(1)
  M <- cbind(rnorm(50, sd = 3), rnorm(50, sd = 0.2), rep(5, 50))
  out <- standardize_moment(M)
  expect_equal(unname(apply(out$M[, 1:2], 2, sd)), c(1, 1))
  # A constant column has SD < 1e-6, so it is left unscaled.
  expect_equal(out$scale[3], 1)
  expect_equal(out$M[, 3], M[, 3])

  # Supplying a scale vector reuses it.
  out2 <- standardize_moment(M, s = c(2, 2, 2))
  expect_equal(out2$M, M / 2)
})

test_that("rank deficient GMM preserves its estimates but reports the SE failure", {
  Z <- cbind(1, rep(0, 6))
  f <- c(1,1,0,0,1,0)
  fit <- fit_GMM_AHCox_with_se(Z, list(F = f, R = rep(1,6)),
    list(event_tau = f, time_tau = rep(1,6), weight = rep(1,6)), c(log(.5),0))
  expect_true(all(is.finite(fit$beta)))
  expect_true(all(is.na(fit$se)))
  expect_true(nzchar(fit$se_reason))
})

test_that("numerical_jacobian recovers a linear map", {
  A <- matrix(c(1, 2, 3, 4, 5, 6), 3)
  fun <- function(b) as.numeric(A %*% b)
  J <- numerical_jacobian(fun, c(0.5, -1))
  expect_equal(J, A, tolerance = 1e-8)
})

test_that("numerical_jacobian matches an analytic nonlinear Jacobian", {
  fun <- function(b) c(exp(b[1]) * b[2], b[1]^2)
  b <- c(0.3, 2)
  J_true <- rbind(c(exp(b[1]) * b[2], exp(b[1])), c(2 * b[1], 0))
  expect_equal(numerical_jacobian(fun, b), J_true, tolerance = 1e-6)
})

test_that("sandwich_just_identified matches the explicit formula", {
  set.seed(2)
  M <- matrix(rnorm(200), 100, 2)
  A <- matrix(c(2, 0.3, 0.3, 1), 2)
  n <- nrow(M)
  B <- crossprod(scale(M, center = TRUE, scale = FALSE)) / n
  V <- solve(A) %*% B %*% t(solve(A)) / n
  expect_equal(sandwich_just_identified(M, A), sqrt(diag(V)))

  expect_error(sandwich_just_identified(M, matrix(0, 2, 2)), "Singular PO")
})

test_that("sample centering preserves the linear predictor and transforms covariance", {
  Z <- cbind(Intercept = 1, Age = c(40,50,60), LogBili = c(0,1,2), Albumin = c(3,3.5,4))
  L <- centering_matrix(Z)
  Zc <- Z %*% L
  expect_equal(Zc[,1], Z[,1])
  expect_equal(colMeans(Zc[,-1]), rep(0,3))
  b <- solve(L, beta_true)
  expect_equal(as.numeric(Zc %*% b), as.numeric(Z %*% beta_true))
  expect_equal(as.numeric(L %*% b), unname(beta_true))
  V <- diag(1:4)
  expect_equal((L %*% V %*% t(L))[1,1], sum(diag(V) * colMeans(Z)^2))
})

test_that("moment_PO and moment_AHCox build Z * residual", {
  Z <- cbind(1, c(0, 1, 2))
  beta <- c(log(0.5), 0)
  po <- list(F = c(0.5, 1, 0), R = c(1, 2, 3))
  M <- moment_PO(beta, Z, po)
  resid <- po$F - 0.5 * po$R
  expect_equal(M, Z * resid)

  ipcw <- list(weight = c(1, 2, 0), event_tau = c(1, 0, 1), time_tau = c(1, 1, 1))
  M2 <- moment_AHCox(beta, Z, ipcw)
  expect_equal(M2, Z * (ipcw$weight * (ipcw$event_tau - 0.5)))
})

test_that("moments are capped so exp(Z beta) never overflows", {
  Z <- matrix(1, 2, 1)
  po <- list(F = c(0, 0), R = c(1, 1))
  expect_true(all(is.finite(moment_PO(100, Z, po))))
})
