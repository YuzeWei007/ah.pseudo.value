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

test_that("safe_solve inverts and ridges a singular matrix", {
  A <- matrix(c(2, 1, 1, 3), 2)
  expect_equal(safe_solve(A) %*% A, diag(2))

  singular <- matrix(0, 2, 2)
  inv <- safe_solve(singular, ridge = 1e-2)
  expect_equal(inv, diag(100, 2))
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

  expect_equal(
    sandwich_just_identified(M, matrix(0, 2, 2)),
    c(NA_real_, NA_real_)
  )
})

test_that("centering transforms are inverse and preserve the linear predictor", {
  center_vec <- get_center_from_pbc_pool(pbc_pool)
  expect_length(center_vec, 3)
  expect_equal(center_vec[1], mean(pbc_pool$data$age))

  Z <- cbind(
    Intercept = 1,
    Age = c(40, 50, 60),
    LogBili = c(0, 1, 2),
    Albumin = c(3, 3.5, 4)
  )
  Zc <- make_Z_centered(Z, center_vec)
  expect_equal(colnames(Zc), colnames(Z))
  expect_equal(Zc[, 1], Z[, 1])
  expect_equal(Zc[, 2], Z[, 2] - center_vec[1])

  b_c <- raw_beta_to_centered(beta_true, center_vec)
  expect_equal(names(b_c), names(beta_true))
  expect_equal(b_c[2:4], beta_true[2:4])
  expect_equal(as.numeric(Zc %*% b_c), as.numeric(Z %*% beta_true))
  expect_equal(centered_beta_to_raw(b_c, center_vec), beta_true)

  # Variance transform matches the linear map beta_raw = L beta_c.
  L <- diag(4)
  L[1, 2:4] <- -center_vec
  V_c <- diag(c(1, 2, 3, 4))
  expect_equal(centered_var_to_raw(V_c, center_vec), L %*% V_c %*% t(L))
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
