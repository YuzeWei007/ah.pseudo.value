# ============================================================
# main.R
# Main script for PO-only / AH-Cox-only / Stacked-GMM-AH-Cox simulation
#
# All helper functions are stored in R/utility.R.
# Run from the repository root with:
#   Rscript sim-reprod/main.R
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

beta_true <- c(
  Intercept = -1.2340,
  Age       =  0.0387,
  LogBili   =  0.8371,
  Albumin   = -1.1590
)

tau <- 7
n_sample <- 300

# Override with AH_GMM_NSIM for a quick test, for example:
#   AH_GMM_NSIM=10 Rscript main.R
nsim <- as.integer(Sys.getenv("AH_GMM_NSIM", unset = "1000"))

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
stopifnot(nsim > 0L, !anyDuplicated(settings$ID), !anyDuplicated(settings$Seed))
# An optional base-seed override shifts every setting by the same offset.
if (nzchar(Sys.getenv("AH_GMM_SEED"))) {
  base_seed <- as.integer(Sys.getenv("AH_GMM_SEED"))
  settings$Seed <- base_seed + (settings$Seed - settings$Seed[1])
}
stopifnot(all(is.finite(settings$Seed)))
settings$nsim <- nsim
settings$IPCW_method <- ifelse(settings$Censoring == "none", "AH-Ind (KM)", "AH-Cox")
ids <- commandArgs(trailingOnly = TRUE)
if (length(ids)) {
  stopifnot(all(ids %in% settings$ID), !anyDuplicated(ids))
  settings <- settings[settings$ID %in% ids, ]
}
run_label <- if (nsim == 1000L && !length(ids) && !nzchar(Sys.getenv("AH_GMM_SEED"))) "latest" else
  paste0("B", nsim, "_", if (length(ids)) paste(ids, collapse = "_") else "all",
         if (nzchar(Sys.getenv("AH_GMM_SEED"))) paste0("_seed", base_seed) else "")
out <- Sys.getenv("AH_GMM_OUTPUT_DIR", file.path(project_dir, "results", run_label))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
save_csv(settings, "settings_used.csv")
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
sources <- c("sim-reprod/main.R", "sim-reprod/settings.csv", "R/utility.R",
             "R/fun-ahreg-20261126.R", "R/fun-cox1-20261126.R")
save_csv(data.frame(File = sources, MD5 = unname(tools::md5sum(file.path(project_dir, sources)))),
         "sources.csv")

run_setting <- function(i) {
  row <- settings[i, ]
  set.seed(row$Seed)
  message("Running ", row$ID)
  res <- run_sim(nsim, n_sample, beta_true, tau, pbc_pool, row$Weibull_shape,
                 row$Censoring, methods, po_cd_ipcw_method)
  saveRDS(res, file.path(out, paste0("raw_", row$ID, ".rds")))
  summary <- summ_all(res, row, beta_true, z_crit)
  save_csv(summary, paste0("summary_", row$ID, ".csv"))
  fail <- res$failures
  if (!is.null(fail)) fail$ID <- row$ID
  message("Finished ", row$ID, ": ", NROW(fail), " method failures")
  list(summary = summary, failures = fail, rates = data.frame(ID = row$ID,
       t(colMeans(res$rates, na.rm = TRUE))))
}
cores <- as.integer(Sys.getenv("AH_GMM_CORES", "1"))
stopifnot(cores >= 1L)
parts <- parallel::mclapply(seq_len(nrow(settings)), run_setting, mc.cores = cores,
                            mc.set.seed = FALSE, mc.preschedule = FALSE)
if (!all(vapply(parts, is.list, logical(1))) || any(vapply(parts, is.null, logical(1))))
  stop("Setting failed; do not use partial outputs.")
combine <- function(key) do.call(rbind, lapply(parts, "[[", key))
fail <- combine("failures")
if (is.null(fail)) fail <- data.frame(Replicate = integer(), Estimator = character(),
  Stage = character(), Parameters = character(), Reason = character(), ID = character())
save_csv(fail, "failures.csv")
save_csv(combine("rates"), "censoring_check.csv")
summary_long <- combine("summary")
save_csv(summary_long, "simulation_summary_long.csv")
for (field in c("Rel_Bias", "Coverage", "Estimate", "Empirical_SD", "Mean_SE")) {
  save_csv(make_wide_table(summary_long, field), paste0(field, "_wide.csv"))
}
if (all(c("PO-only", "AH-Cox-only", "Stacked-GMM-AH-Cox") %in% methods)) {
  save_csv(make_comparison_table(summary_long, conf_level), "comparison.csv")
  save_csv(make_target_check_table(summary_long, conf_level), "target_check.csv")
}
message("Saved to ", normalizePath(out))
