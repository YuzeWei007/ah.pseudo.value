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
# local = TRUE so utility functions see the globals defined below.
source(file.path(project_dir, "R", "utility.R"), local = TRUE)

# Globals that utility.R functions read (set in main.R for real runs).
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

result_slots <- c(
  "PO",
  "PO_group_specific",
  "PO_group_specific_quantileCensoring",
  "PO_covariate_dependent",
  "AHCox",
  "GMM",
  "GMM_PO_GS",
  "GMM_PO_GS_quantileCensoring"
)

# Same 8-setting grid as sim-reprod/main.R.
make_setting_grid <- function(nsim) {
  data.frame(
    Model = rep(c("Model 1", "Model 2"), each = 4),
    Weibull_shape = rep(c(1.0, 2.0), each = 4),
    Censoring = rep(
      c("none", "independent", "group_specific", "covariate_dependent"),
      times = 2
    ),
    Censoring_label = rep(
      c(
        "(a) no censoring",
        "(b) independent censoring",
        "(c) group-specific censoring",
        "(d) covariate-dependent censoring"
      ),
      times = 2
    ),
    IPCW_method = rep("AH-Cox via embedded fun-ahreg.R", 8),
    nsim = nsim,
    stringsAsFactors = FALSE
  )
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
  for (slot in result_slots) {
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
  list(
    beta_true = beta,
    res = list(
      beta = beta_list,
      se = se_list,
      observed_random_censor_rate = runif(nsim),
      potential_censor_rate_at_tau = runif(nsim),
      total_censor_rate = runif(nsim)
    )
  )
}

# Long summary in the format main.R writes to simulation_summary_long.csv.
fake_summary_long <- function(nsim = 20, seed = 1) {
  set.seed(seed)
  grid <- make_setting_grid(nsim)
  out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    summ_all(fake_run_sim(nsim), grid[i, , drop = FALSE])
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
