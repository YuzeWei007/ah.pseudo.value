# Shared setup for the test suite. testthat sources helper-*.R files
# before running any test file.

suppressPackageStartupMessages(library(survival))

# Optional packages are only needed by a few utility functions
# (get_PO*, solve_root_safe) and by the full main.R integration test.
for (pkg in c("pseudo", "rootSolve", "eventglm")) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}

find_project_dir <- function() {
  dir <- normalizePath(getwd())
  repeat {
    if (file.exists(file.path(dir, "R", "utility.R")) &&
        dir.exists(file.path(dir, "sim-reprod"))) {
      return(dir)
    }
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Cannot locate the project root (R/utility.R) from ", getwd())
    }
    dir <- parent
  }
}

project_dir <- find_project_dir()
# Load the project functions in the test environment.
source(file.path(project_dir, "R", "utility.R"), local = TRUE)
source(file.path(project_dir, "R", "variance_correction.R"), local = TRUE)

# Shared fixtures for simulation and reporting tests.
beta_true <- c(
  Intercept = -1.2340,
  Age       =  0.0387,
  LogBili   =  0.8371,
  Albumin   = -1.1590
)
tau <- 7
conf_level <- 0.95
z_crit <- qnorm(1 - (1 - conf_level) / 2)

pbc_pool <- prepare_pbc_pool()

estimator_names <- c(
  "PO-only",
  "PO_group_specific",
  "PO_group_specific_quantileCensoring",
  "PO_covariate_dependent",
  "AH-Cox-only",
  "Stacked-GMM-AH-Cox",
  "Stacked-GMM-POGS-AH-Cox",
  "Stacked-GMM-POGS-quantileCensoring-AH-Cox"
)

# Load the same setting IDs and seeds as the simulation.
make_setting_grid <- function(nsim) {
  grid <- read.csv(file.path(project_dir, "sim-reprod", "settings.csv"))
  grid$IPCW_method <- ifelse(grid$Censoring == "none", "AH-Ind (KM)", "AH-Cox")
  grid$nsim <- nsim
  grid
}

# A run_sim()-shaped object filled with synthetic estimates, so the
# summary and table code can be exercised without running the fits.
fake_run_sim <- function(nsim, beta = beta_true, sd = 0.1, se = 0.1,
                         na_slots = "PO_covariate_dependent") {
  p <- length(beta)
  make_mat <- function(fill) {
    m <- fill
    colnames(m) <- names(beta)
    m
  }
  beta_list <- list()
  se_list <- list()
  for (slot in estimator_names) {
    if (slot %in% na_slots) {
      beta_list[[slot]] <- make_mat(matrix(NA_real_, nsim, p))
      se_list[[slot]] <- make_mat(matrix(NA_real_, nsim, p))
    } else {
      beta_list[[slot]] <- make_mat(
        matrix(rnorm(nsim * p, mean = rep(beta, each = nsim), sd = sd), nsim, p)
      )
      se_list[[slot]] <- make_mat(matrix(se, nsim, p))
    }
  }
  list(beta = beta_list, se = se_list)
}

# Long summary in the format main.R writes to simulation_summary_long.csv.
fake_summary_long <- function(nsim = 20, seed = 1) {
  set.seed(seed)
  grid <- make_setting_grid(nsim)
  out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    summ_all(fake_run_sim(nsim), grid[i, , drop = FALSE], beta_true, z_crit)
  }))
  num_cols <- sapply(out, is.numeric)
  out[num_cols] <- lapply(out[num_cols], round, 4)
  out
}

rscript_bin <- function() {
  file.path(R.home("bin"), "Rscript")
}

# Run an Rscript and return list(status, output).
run_rscript <- function(script, args = character(), env = character()) {
  output <- suppressWarnings(system2(
    rscript_bin(),
    c(shQuote(script), shQuote(args)),
    stdout = TRUE,
    stderr = TRUE,
    env = env
  ))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  list(status = status, output = output)
}

has_sim_packages <- function() {
  all(vapply(
    c("pseudo", "rootSolve", "eventglm"),
    requireNamespace,
    logical(1),
    quietly = TRUE
  ))
}

# Delete-one pseudo-value of a whole statistic.
jackknife_values <- function(stat, n) {
  full <- stat(seq_len(n))
  t(vapply(seq_len(n), function(j) n * full - (n - 1) * stat(seq_len(n)[-j]),
           numeric(length(full))))
}
