# End-to-end smoke test: sim-reprod/main.R with a tiny number of
# replications, followed by both table scripts on its output.
#
# Needs pseudo, rootSolve and eventglm. Takes a few minutes; set
# AH_GMM_SKIP_INTEGRATION=true to skip it.

test_that("main.R -> make_table2.R / make_table3.R runs end to end", {
  skip_if_not(has_sim_packages(), "pseudo, rootSolve and eventglm required")
  skip_if(
    identical(tolower(Sys.getenv("AH_GMM_SKIP_INTEGRATION")), "true"),
    "AH_GMM_SKIP_INTEGRATION=true"
  )

  nsim <- as.integer(Sys.getenv("AH_GMM_TEST_NSIM", unset = "3"))
  tmp <- withr::local_tempdir()
  results_dir <- file.path(tmp, "results")

  res <- run_rscript(
    file.path(project_dir, "sim-reprod", "main.R"),
    env = c(
      paste0("AH_GMM_NSIM=", nsim),
      "AH_GMM_SEED=2026",
      paste0("AH_GMM_OUTPUT_DIR=", shQuote(results_dir))
    )
  )
  expect_equal(res$status, 0L, info = paste(tail(res$output, 40), collapse = "\n"))

  summary_file <- file.path(results_dir, "simulation_summary_long.csv")
  expect_true(file.exists(summary_file))

  s <- read.csv(summary_file, stringsAsFactors = FALSE)
  expect_equal(nrow(s), 8 * 8 * 4)
  expect_true(all(s$nsim == nsim))
  expect_setequal(unique(s$Estimator), estimator_names)

  # Inactive estimator is all-NA; every active one fit at least once.
  inactive <- s$Estimator == "PO_covariate_dependent"
  expect_true(all(s$Success[inactive] == 0))
  expect_true(all(s$Success[!inactive] >= 1))

  # Censoring summaries are sane.
  times <- list.files(results_dir, pattern = "_censoring_check_.*\\.csv$", full.names = TRUE)
  expect_length(times, 1)
  cc <- read.csv(times)
  expect_equal(cc$Mean_observed_random_censor_rate[cc$Censoring == "none"], c(0, 0))
  expect_true(all(cc$Mean_total_censor_rate > 0 & cc$Mean_total_censor_rate < 1))

  for (script in c("make_table2.R", "make_table3.R")) {
    out_tex <- file.path(tmp, sub("make_", "", sub("\\.R$", ".tex", script)))
    tr <- run_rscript(
      file.path(project_dir, "sim-reprod", script),
      c(summary_file, out_tex)
    )
    expect_equal(tr$status, 0L, info = paste(tr$output, collapse = "\n"))
    tex <- readLines(out_tex)
    expect_true(any(grepl(paste0("$B = ", nsim, "$"), tex, fixed = TRUE)))
  }

  # Same seed reproduces the same summary.
  if (identical(tolower(Sys.getenv("AH_GMM_TEST_REPRODUCE")), "true")) {
    results_dir2 <- file.path(tmp, "results2")
    res2 <- run_rscript(
      file.path(project_dir, "sim-reprod", "main.R"),
      env = c(
        paste0("AH_GMM_NSIM=", nsim),
        "AH_GMM_SEED=2026",
        paste0("AH_GMM_OUTPUT_DIR=", shQuote(results_dir2))
      )
    )
    expect_equal(res2$status, 0L)
    s2 <- read.csv(file.path(results_dir2, "simulation_summary_long.csv"))
    expect_equal(s2, s)
  }
})
