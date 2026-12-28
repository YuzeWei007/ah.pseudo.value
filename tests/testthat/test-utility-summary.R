# Tests for simulation summaries and wide/comparison tables.

setting_row <- make_setting_grid(4)[2, , drop = FALSE]

test_that("summ_one computes bias, SD, SE and coverage", {
  truth <- c(a = 1, b = -2)
  beta_mat <- cbind(c(0.9, 1.1, 1.0, 1.4), c(-2, -2.2, NA, -1.8))
  se_mat <- cbind(c(0.2, 0.2, 0.2, 0.2), c(0.1, 0.1, 0.1, 0.1))
  out <- summ_one(beta_mat, se_mat, truth, "Est", setting_row)

  expect_equal(nrow(out), 2)
  expect_equal(out$Parameter, c("a", "b"))
  expect_equal(out$Estimate[1], mean(beta_mat[, 1]))
  expect_equal(out$Bias[1], mean(beta_mat[, 1]) - 1)
  expect_equal(out$Rel_Bias[2], (mean(c(-2, -2.2, -1.8)) + 2) / -2)
  expect_equal(out$Empirical_SD[1], sd(beta_mat[, 1]))
  expect_equal(out$Mean_SE, c(0.2, 0.1))
  # 1.4 - 1.96 * 0.2 > 1, so one of four intervals misses.
  expect_equal(out$Coverage[1], 0.75)
  # NA rows are dropped; -2.2 and -1.8 both miss with SE 0.1.
  expect_equal(out$Success, c(4, 3))
  expect_equal(out$Coverage[2], 1 / 3)
  expect_equal(out$Model, rep(setting_row$Model, 2))
  expect_equal(out$Censoring, rep(setting_row$Censoring, 2))
})

test_that("summ_one marks an estimator with no valid fits", {
  truth <- c(a = 1)
  out <- summ_one(matrix(NA_real_, 3, 1), matrix(NA_real_, 3, 1), truth, "X", setting_row)
  expect_equal(out$Success, 0)
  expect_true(is.na(out$Estimate))
  expect_true(is.na(out$Coverage))
  expect_equal(out$True, 1)
})

test_that("summ_all handles explicitly supplied inactive estimator slots", {
  set.seed(30)
  out <- summ_all(fake_run_sim(10), setting_row, beta_true, z_crit)
  expect_equal(nrow(out), 8 * 4)
  expect_equal(unique(out$Estimator), estimator_names)
  expect_true(all(out$Success[out$Estimator == "PO_covariate_dependent"] == 0))
  expect_true(all(out$Success[out$Estimator == "PO-only"] == 10))
})

test_that("make_wide_table gives 32 ordered rows with one column per estimator", {
  summary_long <- fake_summary_long(nsim = 10)
  expect_equal(nrow(summary_long), 256)

  wide <- make_wide_table(summary_long, "Rel_Bias")
  expect_equal(dim(wide), c(32, 12))
  expect_equal(names(wide), c(
    "Model", "Weibull_shape", "Censoring_label", "Parameter", estimator_names
  ))
  expect_equal(wide$Model, rep(c("Model 1", "Model 2"), each = 16))
  expect_equal(wide$Parameter[1:4], names(beta_true))

  row <- summary_long[
    summary_long$Model == "Model 2" &
      summary_long$Censoring == "group_specific" &
      summary_long$Parameter == "Age" &
      summary_long$Estimator == "AH-Cox-only",
  ]
  wide_row <- wide[
    wide$Model == "Model 2" &
      wide$Censoring_label == "(c) group-specific censoring" &
      wide$Parameter == "Age",
  ]
  expect_equal(wide_row$`AH-Cox-only`, row$Rel_Bias)
})

test_that("make_comparison_table and make_target_check_table add indicators", {
  summary_long <- fake_summary_long(nsim = 10)

  comp <- make_comparison_table(summary_long)
  expect_equal(nrow(comp), 32)
  expect_true(all(c(
    "GMM_better_than_AHCox_bias",
    "GMM_SD_smaller_than_PO",
    "GMM_SD_best",
    "GMM_better_than_AHCox_coverage"
  ) %in% names(comp)))
  expect_type(comp$GMM_SD_best, "logical")

  chk <- make_target_check_table(summary_long)
  expect_equal(nrow(chk), 32)
  expect_equal(
    chk$GMM_SD_best,
    chk$`SD_Stacked-GMM-AH-Cox` < chk$`SD_PO-only` &
      chk$`SD_Stacked-GMM-AH-Cox` < chk$`SD_AH-Cox-only`
  )
  expect_true(all(chk$Bias_range_abs >= 0))
})

test_that("an SE failure preserves the coefficient in bias and ESD", {
  s <- summ_one(matrix(1:3), matrix(c(NA_real_, 0, .3)), c(a = 2), "test", setting_row, 1.96)
  expect_equal(s$N_est, 3)
  expect_equal(s$N_se, 1)
  expect_equal(s$Estimate, 2)
  expect_equal(s$Empirical_SD, 1)
  expect_equal(s$Mean_SE, .3)
  expect_equal(s$Coverage, 0)
})
