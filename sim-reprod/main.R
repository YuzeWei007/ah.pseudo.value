# ============================================================
# main.R
# Runs every simulation behind the main and supplementary tables:
#   1. main simulation: 1000 replications per setting (Tables 1 and 2);
#   2. analytic against bootstrap SE: 300 further data sets per setting with
#      200 resamples each (supplementary tables).
#
# All helper functions are stored in R/. Run from the repository root with:
#   Rscript sim-reprod/main.R            # all eight settings
#   Rscript sim-reprod/main.R 1b 2c      # selected settings
#
# Environment variables:
#   AH_GMM_NSIM        replications in part 1 (default 1000)
#   AH_GMM_BOOT_REPS   data sets in part 2 (default 300, at most AH_GMM_NSIM; 0 skips it)
#   AH_GMM_BOOT_B      resamples per data set in part 2 (default 200)
#   AH_GMM_CORES       parallel workers for part 2 (default 1; use 1 on Windows)
#   AH_GMM_SEED        first seed (default 2026); shifts all seeds by the same offset
#   AH_GMM_OUTPUT_DIR  output directory (default results/simulation for the full run)
# ============================================================

rm(list = ls())

library(survival)
library(pseudo)
library(rootSolve)
library(eventglm)

# Resolve the repository root without relying on the user's working directory.
command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)

if (length(file_arg) > 0) {
  script_file <- normalizePath(gsub("~+~", " ", sub("^--file=", "", file_arg[1]), fixed = TRUE))
} else {
  script_file <- tryCatch(
    normalizePath(sys.frame(1)$ofile),
    error = function(e) NA_character_
  )
}

if (is.na(script_file)) {
  stop("Cannot locate this script. Run it with Rscript from the repository.")
}

script_dir <- dirname(script_file)
project_dir <- dirname(script_dir)
utility_file <- file.path(project_dir, "R", "utility.R")

if (!file.exists(utility_file)) {
  stop("Cannot find utility file: ", utility_file)
}

source(utility_file)
source(file.path(project_dir, "R", "variance_correction.R"))

beta_true <- c(
  Intercept = -1.2340,
  Age       =  0.0387,
  LogBili   =  0.8371,
  Albumin   = -1.1590
)

tau <- 7
n_sample <- 300

env_int <- function(name, default) {
  value <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(value) || value < 0L) stop(name, " must be a nonnegative integer")
  value
}
nsim <- env_int("AH_GMM_NSIM", 1000)
boot_reps <- min(env_int("AH_GMM_BOOT_REPS", 300), nsim)
boot_B <- env_int("AH_GMM_BOOT_B", 200)
cores <- env_int("AH_GMM_CORES", 1)
stopifnot(nsim > 0L, cores > 0L, boot_reps == 0L || (boot_reps > 1L && boot_B > 1L))

conf_level <- 0.95
z_crit <- qnorm(1 - (1 - conf_level) / 2)

# ============================================================
# Method flags
# ============================================================

run_PO_regular <- TRUE
run_PO_group_specific <- TRUE
run_PO_covariate_dependent <- FALSE
run_AHCox <- TRUE
run_GMM <- TRUE
run_GMM_PO_GS <- TRUE
run_PO_group_specific_quantileCensoring <- TRUE
run_GMM_PO_GS_quantileCensoring <- TRUE

#po_cd_ipcw_method <- "hajek"
po_cd_ipcw_method <- "binder"

methods <- c(
  if (run_PO_regular) "PO-only",
  if (run_PO_group_specific) "PO_group_specific",
  if (run_PO_covariate_dependent) "PO_covariate_dependent",
  if (run_AHCox) "AH-Cox-only",
  if (run_GMM) "Stacked-GMM-AH-Cox",
  if (run_GMM_PO_GS) "Stacked-GMM-POGS-AH-Cox",
  if (run_PO_group_specific_quantileCensoring) {
    "PO_group_specific_quantileCensoring"
  },
  if (run_GMM_PO_GS_quantileCensoring) {
    "Stacked-GMM-POGS-quantileCensoring-AH-Cox"
  }
)


# ============================================================
# PBC covariate pool
# ============================================================

pbc_pool <- prepare_pbc_pool()

cat("\nPBC covariate pool size:\n")
print(nrow(pbc_pool$data))

cat("\nAge range after possible conversion:\n")
print(range(pbc_pool$data$age))

settings <- read.csv(file.path(script_dir, "settings.csv"))
stopifnot(!anyDuplicated(settings$ID), !anyDuplicated(settings$Seed))
# An optional base-seed override shifts every setting by the same offset.
if (nzchar(Sys.getenv("AH_GMM_SEED"))) {
  base_seed <- as.integer(Sys.getenv("AH_GMM_SEED"))
  shift <- base_seed - settings$Seed[1]
  settings$Seed <- settings$Seed + shift
  settings$Boot_seed <- settings$Boot_seed + shift
}
stopifnot(all(is.finite(settings$Seed)), all(is.finite(settings$Boot_seed)))
settings$nsim <- nsim
settings$IPCW_method <- ifelse(settings$Censoring == "none", "AH-Ind (KM)", "AH-Cox")
ids <- commandArgs(trailingOnly = TRUE)
if (length(ids)) {
  stopifnot(all(ids %in% settings$ID), !anyDuplicated(ids))
  settings <- settings[settings$ID %in% ids, ]
}
full_design <- nsim == 1000L && boot_reps == 300L && boot_B == 200L && !length(ids) &&
  !nzchar(Sys.getenv("AH_GMM_SEED"))
run_label <- if (full_design) "simulation" else
  paste0("B", nsim, "_", if (length(ids)) paste(ids, collapse = "_") else "all",
         if (nzchar(Sys.getenv("AH_GMM_SEED"))) paste0("_seed", base_seed) else "")
out <- Sys.getenv("AH_GMM_OUTPUT_DIR", file.path(project_dir, "results", run_label))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
save_csv(cbind(settings, Boot_reps = boot_reps, Boot_B = boot_B), "settings_used.csv")
# Columns of the summaries that describe the setting.
settings_main <- settings[names(settings) != "Boot_seed"]
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
sources <- c("sim-reprod/main.R", "sim-reprod/settings.csv", "R/utility.R",
             "R/variance_correction.R", "R/fun-ahreg-20261126.R", "R/fun-cox1-20261126.R")
save_csv(data.frame(File = sources, MD5 = unname(tools::md5sum(file.path(project_dir, sources)))),
         "sources.csv")

# ============================================================
# Part 1: main simulation
# ============================================================

run_setting <- function(i) {
  row <- settings_main[i, ]
  set.seed(row$Seed)
  message("Running ", row$ID)
  res <- run_sim(nsim, n_sample, beta_true, tau, pbc_pool, row$Weibull_shape,
                 row$Censoring, methods, po_cd_ipcw_method, correct_se = TRUE)
  saveRDS(res, file.path(out, paste0("raw_", row$ID, ".rds")))
  summary <- summ_all(res, row, beta_true, z_crit)
  save_csv(summary, paste0("summary_", row$ID, ".csv"))
  fail <- res$failures
  if (!is.null(fail)) fail$ID <- row$ID
  message("Finished ", row$ID, ": ", NROW(fail), " method failures")
  list(summary = summary, failures = fail, rates = data.frame(ID = row$ID,
       t(colMeans(res$rates, na.rm = TRUE))),
       checks = support_row(row$ID, res$checks))
}
# Worst case over replicates: smallest risk sets, largest weight and largest linear predictor.
# n_QC_risk_below_5 counts replicates whose smallest QC stratum has fewer than 5 at risk at tau.
support_row <- function(id, x) {
  over <- function(k, f) if (all(is.na(x[, k]))) NA_real_ else f(x[!is.na(x[, k]), k])
  data.frame(ID = id, n_risk_tau = over("n_risk_tau", min), n_risk_tau_GS = over("n_risk_tau_GS", min),
    n_risk_tau_QC = over("n_risk_tau_QC", min),
    n_QC_risk_below_5 = over("n_risk_tau_QC", function(v) sum(v < 5)),
    max_ipcw = over("max_ipcw", max), median_max_ipcw = over("max_ipcw", median),
    max_lp = over("max_lp", max), cap_active = over("max_lp", function(v) sum(v >= 20)))
}
parts <- lapply(seq_len(nrow(settings)), run_setting)
combine <- function(key) do.call(rbind, lapply(parts, "[[", key))
fail <- combine("failures")
if (is.null(fail)) fail <- data.frame(Replicate = integer(), Estimator = character(),
  Stage = character(), Parameters = character(), Reason = character(), ID = character())
save_csv(fail, "failures.csv")
save_csv(combine("rates"), "censoring_check.csv")
save_csv(combine("checks"), "support_check.csv")
summary_long <- combine("summary")
save_csv(summary_long, "simulation_summary_long.csv")
for (field in c("Rel_Bias", "Coverage", "Estimate", "Empirical_SD", "Mean_SE")) {
  save_csv(make_wide_table(summary_long, field), paste0(field, "_wide.csv"))
}
if (all(c("PO-only", "AH-Cox-only", "Stacked-GMM-AH-Cox") %in% methods)) {
  save_csv(make_comparison_table(summary_long, conf_level), "comparison.csv")
  save_csv(make_target_check_table(summary_long, conf_level), "target_check.csv")
}

# ============================================================
# Part 2: analytic against bootstrap SE
# ============================================================

if (boot_reps > 0L) {
  comparison <- lapply(seq_len(nrow(settings)), function(i) {
    row <- settings[i, ]
    message("Bootstrap comparison ", row$ID)
    res <- run_bootstrap_comparison(boot_reps, boot_B, row$Boot_seed, n_sample, beta_true, tau,
      pbc_pool, row$Weibull_shape, row$Censoring, methods, po_cd_ipcw_method, cores)
    saveRDS(res, file.path(out, paste0("bootstrap_", row$ID, ".rds")))
    summ_bootstrap(res, row[c("ID", "Model", "Censoring", "Boot_seed")], beta_true, boot_B, z_crit)
  })
  save_csv(do.call(rbind, comparison), "bootstrap_summary.csv")
}
message("Saved to ", normalizePath(out))
