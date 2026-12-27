# Run the test suite from the repository root:
#   Rscript tests/run_tests.R
#
# Requires testthat and withr. Tests that need pseudo, rootSolve or
# eventglm are skipped when those packages are not installed.

command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)
tests_dir <- if (length(file_arg) > 0) {
  dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", file_arg[1]), fixed = TRUE)))
} else {
  "tests"
}

library(testthat)
results <- test_dir(
  file.path(tests_dir, "testthat"),
  reporter = ProgressReporter$new(show_praise = FALSE),
  stop_on_failure = TRUE
)
invisible(results)
