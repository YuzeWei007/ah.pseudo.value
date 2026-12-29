# Integration tests for make_sim_tables_main.R and make_sim_tables_supp.R.
# They run the scripts on summaries built from synthetic estimates, so the
# contract between R/utility.R and the table code is checked without the simulation.

table_script <- function(name) file.path(project_dir, "sim-reprod", name)

write_fake_summary <- function(dir, nsim = 25, drop_row = FALSE) {
  s <- fake_summary_long(nsim = nsim)
  if (drop_row) s <- s[-1, ]
  write.csv(s, file.path(dir, "simulation_summary_long.csv"), row.names = FALSE)
  s
}

# run_bootstrap_comparison()-shaped output for every setting.
write_fake_bootstrap <- function(dir, reps = 12, B = 20) {
  set.seed(2)
  methods <- setdiff(estimator_names, "PO_covariate_dependent")
  grid <- make_setting_grid(1)
  fake <- function(centre, spread) matrix(abs(rnorm(28, centre, spread)), 4, 7, dimnames = list(NULL, methods))
  s <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    res <- lapply(seq_len(reps), function(r) list(seed = r,
      beta = matrix(rnorm(28, beta_true, 0.2), 4, 7, dimnames = list(NULL, methods)),
      analytic = fake(0.2, 0.01), bootstrap = fake(0.21, 0.01), boot_success = setNames(rep(B, 7), methods)))
    summ_bootstrap(res, grid[i, c("ID", "Model", "Censoring")], beta_true, B)
  }))
  write.csv(s, file.path(dir, "bootstrap_summary.csv"), row.names = FALSE)
  s
}

cells <- function(line) trimws(strsplit(sub(" *\\\\\\\\\\*?$", "", line), " & ", fixed = TRUE)[[1]])

test_that("make_sim_tables_main.R writes one complete file per model", {
  tmp <- withr::local_tempdir()
  s <- write_fake_summary(tmp)
  out <- file.path(tmp, "tables")
  res <- run_rscript(table_script("make_sim_tables_main.R"), c(tmp, out))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_setequal(list.files(out), c("table1.tex", "table2.tex"))
  for (k in 1:2) {
    tex <- readLines(file.path(out, paste0("table", k, ".tex")))
    expect_equal(sum(grepl(paste0("\\label{tab:model", k, "}"), tex, fixed = TRUE)), 1)
    caption <- grep("\\caption", tex, value = TRUE, fixed = TRUE)
    expect_match(caption, paste0("Model~", k, " "), fixed = TRUE)
    expect_match(caption, "$B = 25$ replications", fixed = TRUE)
    # Plain layout: no italics, footnote marks or success counts.
    expect_false(any(grepl("textit|dagger|Success", tex)))
    rows <- grep("(Intercept|Age|LogBili|Albumin) &", tex, value = TRUE)
    expect_length(rows, 16)
    expect_true(all(vapply(rows, function(r) length(cells(r)), 1L) == 3 + 7 * 4))
    expect_false(any(grepl("NA|NaN", rows)))
  }

  # Values of one cell block: RB in percent with one decimal, the rest with three.
  row <- s[s$Model == "Model 2" & s$Censoring == "group_specific" &
             s$Parameter == "Intercept" & s$Estimator == "AH-Cox-only", ]
  got <- cells(grep("^\\(c\\) Group-specific & Intercept", tex, value = TRUE))
  expect_equal(got[3], sprintf("$%.3f$", row$True))
  expect_equal(got[16:19], c(sprintf("$%.1f$", round(100 * row$Rel_Bias, 1) + 0),
    sprintf("%.3f", c(row$Empirical_SD, row$Mean_SE, row$Coverage))))
})

test_that("make_sim_tables_supp.R writes one complete file per model", {
  tmp <- withr::local_tempdir()
  s <- write_fake_bootstrap(tmp)
  out <- file.path(tmp, "tables")
  res <- run_rscript(table_script("make_sim_tables_supp.R"), c(tmp, out))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_setequal(list.files(out), c("supp_table1.tex", "supp_table2.tex"))
  for (k in 1:2) {
    tex <- readLines(file.path(out, paste0("supp_table", k, ".tex")))
    expect_equal(sum(grepl(paste0("\\label{tab:supp-se-model", k, "}"), tex, fixed = TRUE)), 1)
    expect_false(any(grepl("working|textit|dagger", tex)))
    rows <- grep("(Intercept|Age|LogBili|Albumin) &", tex, value = TRUE)
    expect_length(rows, 4 * 7 * 4)
    expect_true(all(vapply(rows, function(r) length(cells(r)), 1L) == 11))
  }
  # Last row of Model 2: Albumin, GMM-POGS-QC, setting (d).
  row <- s[s$ID == "2d" & s$Parameter == "Albumin" & grepl("POGS-quantile", s$Estimator), ]
  got <- cells(rows[length(rows)])
  expect_equal(got[8:9], sprintf("%.3f", c(row$Coverage_analytic, row$Coverage_bootstrap)))
  expect_equal(got[10], sprintf("$%.1f$", round(100 * row$Analytic_vs_bootstrap, 1) + 0))
})

test_that("bootstrap summary uses only data sets with all three quantities", {
  m <- c("PO-only", "AH-Cox-only")
  both <- function(x) matrix(x, 4, 2, dimnames = list(NULL, m))
  one <- function(b, a, s) list(seed = 1, beta = both(b), analytic = both(a), bootstrap = both(s),
                                boot_success = setNames(c(10, 10), m))
  truth <- c(a = 1, b = 1, c = 1, d = 1)
  res <- list(one(1, 1, 2), one(3, 0.5, 2), one(9, NA, 2), one(NA, 1, 2), one(9, 1, NA))
  s <- summ_bootstrap(res, data.frame(ID = "t"), truth, B = 20)
  expect_equal(s$Estimator, rep(m, each = 4))
  s <- s[s$Estimator == m[1], ]
  expect_equal(s$N_est, rep(4L, 4))
  expect_equal(s$N_used, rep(2L, 4))
  expect_equal(s$SE_analytic, rep(0.75, 4))
  expect_equal(s$Empirical_SD, rep(sd(c(1, 3)), 4))
  expect_equal(s$Coverage_analytic, rep(0.5, 4))
  expect_equal(s$Coverage_bootstrap, rep(1, 4))
  expect_equal(s$Analytic_vs_bootstrap, rep(0.75 / 2 - 1, 4))
  expect_equal(s$Boot_success_rate, rep(0.5, 4))
})

test_that("table scripts stop on incomplete or missing input and write nothing", {
  tmp <- withr::local_tempdir()
  out <- file.path(tmp, "tables")
  write_fake_summary(tmp, drop_row = TRUE)
  res <- run_rscript(table_script("make_sim_tables_main.R"), c(tmp, out))
  expect_false(res$status == 0L)
  expect_true(any(grepl("exactly one row", res$output)))
  res <- run_rscript(table_script("make_sim_tables_supp.R"), c(tmp, out))
  expect_false(res$status == 0L)
  expect_true(any(grepl("Cannot find", res$output)))
  expect_false(dir.exists(out))
})
