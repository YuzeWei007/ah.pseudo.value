# get_PO() and get_PO_group_specific() against a leave-one-out Kaplan-Meier
# jackknife written out by hand: n * theta - (n - 1) * theta without subject i.

x      <- c(1, 2, 2, 1, 3, 4, 4, 3, 5, 5, 5, 5)   # tied times, follow-up to tau = 5
status <- c(1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0)   # events and censorings before tau
group  <- rep(1:2, 6)
horizon <- 5

# F(tau) and R(tau), the area under S up to tau, from the product-limit formula.
km_by_hand <- function(x, status, tau) {
  event_times <- sort(unique(x[status == 1 & x < tau]))
  surv <- cumprod(vapply(event_times, function(u)
    1 - sum(status == 1 & x == u) / sum(x >= u), numeric(1)))
  steps <- c(1, surv)
  c(F = 1 - steps[length(steps)], R = sum(diff(c(0, event_times, tau)) * steps))
}
leave_one_out <- function(x, status, tau) {
  n <- length(x)
  t(vapply(seq_len(n), function(i)
    n * km_by_hand(x, status, tau) - (n - 1) * km_by_hand(x[-i], status[-i], tau), numeric(2)))
}

test_that("the hand-written Kaplan-Meier agrees with survfit()", {
  fit <- summary(survival::survfit(survival::Surv(x, status) ~ 1), times = horizon, rmean = horizon)
  by_hand <- km_by_hand(x, status, horizon)
  expect_equal(by_hand[["F"]], 1 - fit$surv)
  expect_equal(by_hand[["R"]], unname(fit$table["rmean"]))
})

test_that("get_PO() equals the leave-one-out Kaplan-Meier jackknife", {
  skip_if_not_installed("pseudo")
  po <- get_PO(x, status, horizon)
  ref <- leave_one_out(x, status, horizon)
  expect_equal(as.numeric(po$F), ref[, "F"], tolerance = 1e-10)
  expect_equal(as.numeric(po$R), ref[, "R"], tolerance = 1e-10)
})

test_that("get_PO_group_specific() equals the jackknife within each group", {
  skip_if_not_installed("pseudo")
  po <- get_PO_group_specific(x, status, horizon, group)
  for (g in unique(group)) {
    k <- group == g
    ref <- leave_one_out(x[k], status[k], horizon)
    expect_equal(as.numeric(po$F[k]), ref[, "F"], tolerance = 1e-10)
    expect_equal(as.numeric(po$R[k]), ref[, "R"], tolerance = 1e-10)
  }
  # The grouping matters here, so the pooled values would not pass.
  expect_gt(max(abs(as.numeric(po$F) - leave_one_out(x, status, horizon)[, "F"])), 0.01)
})
