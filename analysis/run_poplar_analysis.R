# ============================================================
# POPLAR data analysis for our method
# PO-only / AH-Ind / Stacked-GMM-AH / group-specific PO extensions
#
# Purpose:
#   Apply our proposed real-data analysis pipeline to the POPLAR OS data.
#
# Methods:
#   1. PO-only
#   2. AH-Ind, independent-censoring AH regression
#   3. Stacked-GMM-PO-AH
#   4. PO-GS, treatment-group-specific PO
#   5. PO-GS-QC, censoring-risk-quartile group-specific PO
#   6. Stacked-GMM-POGS-AH
#   7. Stacked-GMM-POGS-QC-AH
#
# Important:
#   - This script DOES NOT modify utility.R.
#   - It sources your utility file and uses the core functions defined there:
#       ahreg()
#       get_PO()
#       get_PO_group_specific()
#       fit_PO_with_se()
#       moment_PO()
#       moment_AHCox()
#       standardize_moment()
#       numerical_jacobian()
#       fit_GMM_AHCox_with_se()
#       is_bad_beta()
#   - The real-data wrapper functions are defined inside this script.
#
# Required files:
#   1. R/utility.R in the repository root
#   2. an authorized local copy of the POPLAR workbook
#
# Main outputs:
#   1. KM curve PDF
#   2. risk-set table
#   3. censoring association check table
#   4. Cox reference table
#   5. full method comparison table
#   6. treatment-effect table
#   7. average-subject AH table
#   8. primary results, bootstrap SEs and group descriptives (no raw fit archive)
# These go to POPLAR_OUTPUT_DIR, outside the repository.
#
# LaTeX tables (aggregate results only), written to POPLAR_TABLES_DIR (default tables/):
#   table3.tex       main table, inference from the bootstrap
#   supp_table3.tex  analytic against bootstrap standard errors
# ============================================================

rm(list = ls())

library(openxlsx)
library(survival)
library(pseudo)
library(rootSolve)

# ============================================================
# 0. Paths and settings
# ============================================================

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
project_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
utility_file <- file.path(project_dir, "R", "utility.R")

if (!file.exists(utility_file)) {
  stop("Cannot find utility file: ", utility_file)
}

source(utility_file)
source(file.path(project_dir, "R", "variance_correction.R"))

excel_file <- Sys.getenv(
  "POPLAR_DATA_FILE",
  unset = file.path(project_dir, "data", "41591_2018_134_MOESM3_ESM.xlsx")
)

if (!file.exists(excel_file)) {
  stop(
    "Cannot find the POPLAR workbook: ", excel_file,
    "\nProvide an authorized local copy and set POPLAR_DATA_FILE."
  )
}

excel_file <- normalizePath(excel_file, mustWork = TRUE)
output_dir <- Sys.getenv(
  "POPLAR_OUTPUT_DIR",
  unset = file.path(path.expand("~"), "AH_private_results", format(Sys.time(), "%Y%m%d_%H%M%S"))
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
tables_dir <- Sys.getenv("POPLAR_TABLES_DIR", unset = file.path(project_dir, "tables"))
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
tables_dir <- normalizePath(tables_dir)
setwd(output_dir)

excel_sheet <- "POPLAR_Clinical_Data"

tau <- 20
conf_level <- 0.95
z_crit <- qnorm(1 - (1 - conf_level) / 2)

run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
output_prefix <- "poplar_our_method_DA"

# ============================================================
# 1. Read POPLAR data
# ============================================================

D <- as.data.frame(read.xlsx(excel_file, sheet = excel_sheet))

cat("\n============================================================\n")
cat("Raw POPLAR data\n")
cat("============================================================\n")
cat("Dimension:\n")
print(dim(D))

cat("\nVariable names:\n")
print(names(D))

# Do not print head(D), because it may display patient-level rows.

# ============================================================
# 2. Helper functions
# ============================================================

upper_trim <- function(x) {
  toupper(trimws(as.character(x)))
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

extract_first_number <- function(x) {
  x <- upper_trim(x)
  out <- suppressWarnings(as.numeric(sub(".*?([0-9]+\\.?[0-9]*).*", "\\1", x)))
  out[!grepl("[0-9]", x)] <- NA_real_
  out
}

format_p <- function(p) {
  ifelse(p < 0.001, "<.001", sub("^0", "", sprintf("%.3f", p)))
}

round_numeric_cols <- function(dat, digits = 4) {
  num_cols <- sapply(dat, is.numeric)
  dat[num_cols] <- lapply(dat[num_cols], round, digits)
  dat
}

print_raw_coding_tables <- function(D) {
  cat("\n============================================================\n")
  cat("Raw variable tables for coding check\n")
  cat("============================================================\n")

  cat("\nTRT01P:\n")
  print(table(D$TRT01P, useNA = "always"))

  cat("\nSEX:\n")
  print(table(D$SEX, useNA = "always"))

  cat("\nHIST:\n")
  print(table(D$HIST, useNA = "always"))

  cat("\nECOGGR:\n")
  print(table(D$ECOGGR, useNA = "always"))

  cat("\nrace2:\n")
  print(table(D$race2, useNA = "always"))

  cat("\nOS.CNSR:\n")
  print(table(D$OS.CNSR, useNA = "always"))

  cat("\nOS summary:\n")
  print(summary(D$OS))
}

select_estimable_covariates <- function(dat, candidate_covariates, force_keep = "trt") {
  selected <- candidate_covariates

  unique_counts <- sapply(dat[, selected, drop = FALSE], function(x) length(unique(x)))
  constant_vars <- names(unique_counts)[unique_counts < 2]

  if (length(constant_vars) > 0) {
    cat("\nWARNING: Dropping constant covariates:\n")
    print(constant_vars)
    selected <- setdiff(selected, constant_vars)
  }

  if (!(force_keep %in% selected)) {
    stop(
      paste0(
        "\nTreatment variable ", force_keep, " is not estimable.",
        "\nCheck treatment coding."
      )
    )
  }

  repeat {
    Z_tmp <- cbind(Intercept = 1, as.matrix(dat[, selected, drop = FALSE]))
    storage.mode(Z_tmp) <- "numeric"

    qr_rank <- qr(Z_tmp)$rank

    if (qr_rank == ncol(Z_tmp)) {
      break
    }

    drop_candidates <- setdiff(selected, force_keep)

    if (length(drop_candidates) == 0) {
      stop("\nDesign matrix remains rank deficient even after keeping only treatment.")
    }

    var_to_drop <- tail(drop_candidates, 1)

    cat("\nWARNING: Design matrix is rank deficient.\n")
    cat("Dropping covariate to restore full rank:\n")
    print(var_to_drop)

    selected <- setdiff(selected, var_to_drop)
  }

  selected
}

make_Z <- function(dat, selected_covariates) {
  Z <- cbind(Intercept = 1, as.matrix(dat[, selected_covariates, drop = FALSE]))
  storage.mode(Z) <- "numeric"
  Z
}

make_display_labels <- function(selected_covariates) {
  label_map <- c(
    trt = "Atezolizumab vs. docetaxel",
    age = "Age (year)",
    male = "Male vs. female",
    squamous = "Squamous vs. other",
    ecog1 = "ECOG PS (>=1 vs. 0)",
    white = "White vs. non-White"
  )

  c("Intercept (baseline AH per month)", unname(label_map[selected_covariates]))
}

make_km_plot <- function(dat, output_file) {
  fit <- survfit(Surv(time, status) ~ trt, data = dat)

  pdf(output_file, width = 7, height = 5)
  plot(
    fit,
    xlab = "Months",
    ylab = "Overall survival probability",
    lty = 1:2,
    mark.time = TRUE
  )
  legend(
    "topright",
    legend = c("Docetaxel", "Atezolizumab"),
    lty = 1:2,
    bty = "n"
  )
  dev.off()

  invisible(fit)
}

make_risk_set_table <- function(dat, tau_values = c(12, 18, 20, 21, 24, 25)) {
  fit <- survfit(Surv(time, status) ~ 1, data = dat)
  ss <- summary(fit, times = tau_values)

  data.frame(
    Tau = ss$time,
    N_risk = ss$n.risk,
    N_event = ss$n.event,
    N_censor = ss$n.censor
  )
}

fit_cox_reference <- function(dat, selected_covariates) {
  fmla <- as.formula(
    paste0(
      "Surv(time, status) ~ ",
      paste(selected_covariates, collapse = " + ")
    )
  )

  fit <- coxph(fmla, data = dat)
  s <- summary(fit)

  out <- data.frame(
    Variable = rownames(s$coef),
    HR = s$coef[, "exp(coef)"],
    Lower_95 = s$conf.int[, "lower .95"],
    Upper_95 = s$conf.int[, "upper .95"],
    P_value = s$coef[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )

  list(fit = fit, table = out)
}

check_censoring_association <- function(dat, selected_covariates, tau) {
  dat$censor_status <- censor_event(dat$time, dat$status, tau)
  dat$time <- pmin(dat$time, tau)
  if (!any(dat$censor_status == 1)) return(list(table = data.frame(Note = "No pre-tau censoring")))

  fmla <- as.formula(
    paste0(
      "Surv(time, censor_status) ~ ",
      paste(selected_covariates, collapse = " + ")
    )
  )

  fit <- coxph(fmla, data = dat)
  s <- summary(fit)

  out <- data.frame(
    Variable = rownames(s$coef),
    HR_for_censoring = s$coef[, "exp(coef)"],
    Lower_95 = s$conf.int[, "lower .95"],
    Upper_95 = s$conf.int[, "upper .95"],
    P_value = s$coef[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )

  list(fit = fit, table = out)
}

check_PH_for_treatment <- function(dat) {
  fit <- coxph(Surv(time, status) ~ trt, data = dat)
  zph <- cox.zph(fit)

  out <- data.frame(
    Test = rownames(zph$table),
    Chisq = zph$table[, "chisq"],
    P_value = zph$table[, "p"],
    stringsAsFactors = FALSE
  )

  list(fit = fit, zph = zph, table = out)
}

# ============================================================
# The AH-Ind arm uses KM, not the QC Cox model. Hold the covariate list fixed.
make_censoring_lp_quantile_group_real <- function(dat, selected_covariates, tau, n_groups = 4L) {
  qc_strata(dat$time, dat$status, tau, dat[, selected_covariates, drop = FALSE], n_groups)
}

fit_all_methods_real <- function(dat, selected_covariates, tau, primary_only = FALSE) {
  Z <- make_Z(dat, selected_covariates)
  p <- ncol(Z)
  time <- pmin(dat$time, tau)
  event <- as.integer(dat$status == 1 & dat$time < tau)
  ah <- attempt(safe_ahreg_call(time, event, Z[, -1, drop = FALSE], tau))
  start <- if (is.null(ah$error)) ah$beta else rep(0, p)
  ipcw <- list(weight = as.numeric(ah$fit$ipcw_information$ipcw),
               event_tau = event, time_tau = time)
  group <- attempt(make_censoring_lp_quantile_group_real(dat, selected_covariates, tau))
  qc <- if (is.list(group)) group else attempt(get_PO_group_specific(time, event, tau, group))
  combine <- function(po) {
    if (!is.null(po$error)) return(po)
    if (!is.null(ah$error)) return(ah)
    attempt(fit_GMM_AHCox_with_se(Z, po, ipcw, start))
  }
  standalone <- function(po) {
    if (!is.null(po$error)) return(po)
    attempt(fit_PO_with_se(Z, po, start))
  }
  fits <- list("PO-GS-QC" = standalone(qc), "AH-Ind" = ah, "GMM-POGS-QC" = combine(qc))
  if (!primary_only) {
    po <- attempt(get_PO(time, event, tau))
    gs <- attempt(get_PO_group_specific(time, event, tau, dat$trt))
    fits <- c(fits, list("PO-only" = standalone(po), "PO-GS" = standalone(gs),
                         "Stacked GMM" = combine(po), "GMM-POGS" = combine(gs)))
  }
  fits <- lapply(fits, function(fit) {
    if (!is.null(fit$error)) fit$beta <- fit$se <- rep(NA_real_, p)
    names(fit$beta) <- names(fit$se) <- colnames(Z)
    fit
  })
  out <- list(Z = Z, qc_group = group, fits = fits)
  # Inputs reused by add_analytic_se(); they are not written to disk.
  if (!primary_only) out <- c(out, list(time = time, event = event, ah = ah, ipcw = ipcw,
                                        po = po, gs = gs, qc = qc))
  out
}

# Replace the SE of every PO and GMM fit by the analytic SE, which includes the
# second-order pseudo-observation term and the estimation of the censoring
# distribution. The AH-Ind SE from ahreg() already includes the latter. For the QC
# methods the fitted strata (qc_group) are treated as fixed. An SE that cannot be
# computed is left missing and recorded as a fit issue.
add_analytic_se <- function(fit_obj, dat, tau) {
  usable <- function(m) if (is.null(fit_obj$fits[[m]]$error)) fit_obj$fits[[m]]$beta
  for (pair in list(list("PO-only", "Stacked GMM", fit_obj$po, NULL, FALSE),
                    list("PO-GS", "GMM-POGS", fit_obj$gs, dat$trt, FALSE),
                    list("PO-GS-QC", "GMM-POGS-QC", fit_obj$qc, fit_obj$qc_group, TRUE))) {
    if (!is.null(pair[[3]]$error)) next
    v <- corrected_se(fit_obj$Z, fit_obj$time, fit_obj$event, tau, pair[[3]], fit_obj$ah,
      fit_obj$ipcw, usable(pair[[1]]), usable(pair[[2]]), strata = pair[[4]],
      strata_estimated = pair[[5]])
    for (k in 1:2) {
      m <- pair[[k]]
      if (is.null(usable(m))) next
      se <- v[[c("PO", "GMM")[k]]]
      problem <- v[[c("PO_error", "GMM_error")[k]]]
      fit_obj$fits[[m]]$se <- if (length(se) == ncol(fit_obj$Z)) se else rep(NA_real_, ncol(fit_obj$Z))
      if (!is.null(problem)) fit_obj$fits[[m]]$error <- paste("Analytic SE:", problem)
    }
  }
  fit_obj
}

bootstrap_primary <- function(dat, selected_covariates, tau, B, seed) {
  stopifnot(is.finite(B), B >= 2L, is.finite(seed))
  set.seed(seed)
  draws <- vector("list", B)
  failures <- list()
  for (i in seq_len(B)) {
    sample_dat <- dat[sample.int(nrow(dat), replace = TRUE), , drop = FALSE]
    res <- fit_all_methods_real(sample_dat, selected_covariates, tau, primary_only = TRUE)
    draws[[i]] <- unlist(lapply(res$fits, function(f) unname(f$beta)), use.names = FALSE)
    for (m in names(res$fits)) {
      why <- res$fits[[m]]$error
      if (!is.null(why)) failures[[length(failures)+1L]] <-
        data.frame(Draw = i, Method = m, Reason = why)
    }
  }
  mat <- do.call(rbind, draws)
  list(se = apply(mat, 2, sd, na.rm = TRUE), success = colSums(is.finite(mat)),
       failures = do.call(rbind, failures))
}

make_method_regression_table <- function(fit_obj, display_labels, conf_level = 0.95) {
  z <- qnorm(1 - (1 - conf_level) / 2)

  out <- data.frame()

  for (method_name in names(fit_obj$fits)) {
    beta <- fit_obj$fits[[method_name]]$beta
    se <- fit_obj$fits[[method_name]]$se

    lower <- beta - z * se
    upper <- beta + z * se
    lower_ratio <- exp(as.numeric(lower))
    upper_ratio <- exp(as.numeric(upper))
    pval <- 2 * (1 - pnorm(abs(beta / se)))

    tmp <- data.frame(
      Method = method_name,
      Variable = display_labels,
      Beta = as.numeric(beta),
      SE = as.numeric(se),
      Measure = ifelse(seq_along(beta) == 1, "Baseline AH", "AH ratio"),
      Exp_beta = exp(as.numeric(beta)),
      Fit_issue = if (is.null(fit_obj$fits[[method_name]]$error)) "" else fit_obj$fits[[method_name]]$error,
      Lower_95 = lower_ratio,
      Upper_95 = upper_ratio,
      CI_95 = paste0(
        "(",
        sprintf("%.3f", lower_ratio),
        "-",
        sprintf("%.3f", upper_ratio),
        ")"
      ),
      CI_length = upper_ratio - lower_ratio,
      P_value = as.numeric(pval),
      P_value_print = format_p(pval),
      stringsAsFactors = FALSE
    )

    out <- rbind(out, tmp)
  }

  out
}

make_average_subject_AH_table <- function(fit_obj, dat, selected_covariates) {
  Z <- fit_obj$Z

  x_doc <- rep(NA_real_, ncol(Z))
  names(x_doc) <- colnames(Z)

  x_doc["Intercept"] <- 1

  for (v in selected_covariates) {
    if (v == "trt") {
      x_doc[v] <- 0
    } else {
      x_doc[v] <- mean(dat[[v]], na.rm = TRUE)
    }
  }

  x_atezo <- x_doc
  x_atezo["trt"] <- 1

  out <- data.frame()

  for (method_name in names(fit_obj$fits)) {
    beta <- fit_obj$fits[[method_name]]$beta

    ah_doc <- as.numeric(exp(sum(x_doc * beta)))
    ah_atezo <- as.numeric(exp(sum(x_atezo * beta)))

    tmp <- data.frame(
      Method = method_name,
      AH_Docetaxel = ah_doc,
      AH_Atezolizumab = ah_atezo,
      AH_difference_Atezolizumab_minus_Docetaxel = ah_atezo - ah_doc,
      AH_ratio_Atezolizumab_vs_Docetaxel = ah_atezo / ah_doc,
      stringsAsFactors = FALSE
    )

    out <- rbind(out, tmp)
  }

  out
}

# ============================================================
# 5. Recode analysis variables
# ============================================================

print_raw_coding_tables(D)

trt_raw <- upper_trim(D$TRT01P)
sex_raw <- upper_trim(D$SEX)
hist_raw <- upper_trim(D$HIST)
race_raw <- upper_trim(D$race2)

ecog_num <- safe_numeric(D$ECOGGR)
missing_ecog <- is.na(ecog_num)
ecog_num[missing_ecog] <- extract_first_number(D$ECOGGR[missing_ecog])

dat <- data.frame(
  time = safe_numeric(D$OS),
  status = 1 - safe_numeric(D$OS.CNSR),
  trt = as.numeric(trt_raw == "MPDL3280A"),
  age = safe_numeric(D$BAGE),
  male = as.numeric(sex_raw %in% c("MALE", "M")),
  squamous = as.numeric(grepl("^SQUAM", hist_raw)),
  ecog1 = as.numeric(ecog_num >= 1),
  white = as.numeric(grepl("^WHITE($|[^A-Z])", race_raw)),
  stringsAsFactors = FALSE
)

cat("\n============================================================\n")
cat("Analysis variables before complete-case filtering\n")
cat("============================================================\n")
cat("\nMissing values:\n")
print(colSums(is.na(dat)))

# Preserve missing categorical fields rather than turning them into reference levels.
dat$male[is.na(sex_raw) | sex_raw == ""] <- NA_real_
dat$squamous[is.na(hist_raw) | hist_raw == ""] <- NA_real_
dat$white[is.na(race_raw) | race_raw == ""] <- NA_real_
dat$trt[is.na(trt_raw) | trt_raw == ""] <- NA_real_
dat <- dat[complete.cases(dat), ]

cat("\n============================================================\n")
cat("Analysis data after complete-case filtering\n")
cat("============================================================\n")
cat("Dimension:\n")
print(dim(dat))

cat("\nCoding checks:\n")
cat("status: 1 = death/event, 0 = censored\n")
print(table(dat$status, useNA = "ifany"))

cat("\ntrt: 1 = atezolizumab / MPDL3280A, 0 = docetaxel\n")
print(table(dat$trt, useNA = "ifany"))

cat("\nmale: 1 = male, 0 = female\n")
print(table(dat$male, useNA = "ifany"))

cat("\nsquamous: 1 = squamous, 0 = other\n")
print(table(dat$squamous, useNA = "ifany"))

cat("\necog1: 1 = ECOG >= 1, 0 = ECOG 0\n")
print(table(dat$ecog1, useNA = "ifany"))

cat("\nwhite: 1 = White, 0 = non-White\n")
print(table(dat$white, useNA = "ifany"))

stopifnot(all(dat$time >= 0))
stopifnot(all(dat$status %in% c(0, 1)))
stopifnot(all(dat$trt %in% c(0, 1)))
stopifnot(all(dat$male %in% c(0, 1)))
stopifnot(all(dat$squamous %in% c(0, 1)))
stopifnot(all(dat$ecog1 %in% c(0, 1)))
stopifnot(all(dat$white %in% c(0, 1)))

# ============================================================
# 6. Select covariates and run diagnostics
# ============================================================

candidate_covariates <- c("trt", "age", "male", "squamous", "ecog1", "white")

selected_covariates <- select_estimable_covariates(
  dat = dat,
  candidate_covariates = candidate_covariates,
  force_keep = "trt"
)

if (!identical(selected_covariates, candidate_covariates))
  stop("The prespecified model is not estimable. Check coding before proceeding.")
display_labels <- make_display_labels(selected_covariates)

cat("\n============================================================\n")
cat("Selected covariates used in our method DA\n")
cat("============================================================\n")
print(selected_covariates)

cat("\nDisplay labels:\n")
print(display_labels)

if (!("squamous" %in% selected_covariates)) {
  cat("\nNOTE: squamous was not included because it was not estimable in this imported data.\n")
  cat("This keeps the model estimable but means the adjusted model is not exactly the same as Uno Table 4.\n")
}

Z_check <- make_Z(dat, selected_covariates)
cat("\nDesign matrix rank:\n")
print(qr(Z_check)$rank)
cat("Number of columns:\n")
print(ncol(Z_check))

# ============================================================
# 7. Descriptive / diagnostic outputs
# ============================================================

km_file <- paste0(output_prefix, "_km_curve_", run_id, ".pdf")
km_fit <- make_km_plot(dat, km_file)

risk_set_table <- make_risk_set_table(
  dat,
  tau_values = c(12, 18, 20, 21, 24, 25)
)

cat("\n============================================================\n")
cat("Risk set table\n")
cat("============================================================\n")
print(risk_set_table)

cox_ref <- fit_cox_reference(dat, selected_covariates)
cox_table <- round_numeric_cols(cox_ref$table, 4)

cat("\n============================================================\n")
cat("Adjusted Cox reference table\n")
cat("============================================================\n")
print(cox_table)

ph_check <- check_PH_for_treatment(dat)
ph_check_table <- round_numeric_cols(ph_check$table, 4)

cat("\n============================================================\n")
cat("Treatment-only PH test\n")
cat("============================================================\n")
print(ph_check_table)

censor_check <- check_censoring_association(dat, selected_covariates, tau)
censoring_check_table <- round_numeric_cols(censor_check$table, 4)

cat("\n============================================================\n")
cat("Censoring association check table\n")
cat("============================================================\n")
print(censoring_check_table)

# ============================================================
# 8. Run our methods
# ============================================================

cat("\n============================================================\n")
cat("Fitting PO-only / PO-GS / PO-GS-QC / AH-Ind / stacked GMM methods\n")
cat("============================================================\n")

fit_methods <- fit_all_methods_real(
  dat = dat,
  selected_covariates = selected_covariates,
  tau = tau
)

fit_methods <- add_analytic_se(fit_methods, dat, tau)

method_table <- make_method_regression_table(
  fit_obj = fit_methods,
  display_labels = display_labels,
  conf_level = conf_level
)

primary <- c("PO-GS-QC", "AH-Ind", "GMM-POGS-QC")
for (m in primary) {
  f <- fit_methods$fits[[m]]
  if (!is.null(f$error)) stop(m, ": ", f$error)
  if (any(!is.finite(f$se) | f$se <= 0)) stop(m, ": invalid standard error")
}
B <- as.integer(Sys.getenv("POPLAR_BOOT_B", "1000"))
boot_seed <- as.integer(Sys.getenv("POPLAR_BOOT_SEED", "20261126"))
boot <- bootstrap_primary(dat, selected_covariates, tau, B, boot_seed)
report <- method_table[method_table$Method %in% primary, ]
stopifnot(identical(report$Method, rep(primary, each = ncol(fit_methods$Z))))
report$Bootstrap_SE_beta <- boot$se
report$Bootstrap_success <- boot$success
report$Bootstrap_B <- B
report$Bootstrap_seed <- boot_seed
# Bootstrap-based Wald inference, in addition to the analytic columns above.
boot_wald <- bootstrap_wald(report$Beta, report$Bootstrap_SE_beta, conf_level)
report$Bootstrap_Lower_95 <- boot_wald$Lower
report$Bootstrap_Upper_95 <- boot_wald$Upper
report$Bootstrap_CI_length <- boot_wald$Upper - boot_wald$Lower
report$Bootstrap_P_value <- boot_wald$P_value
report$Bootstrap_inference_type <- "Wald, SD of log-coefficient bootstrap estimates"
write.csv(report, "poplar_results.csv", row.names = FALSE)
row_labels <- function(i) {
  variable <- gsub(">=", "$\\geq$ ", report$Variable[i], fixed = TRUE)
  name <- if (i == 1 || report$Method[i-1] != report$Method[i]) report$Method[i] else ""
  c(name, variable)
}
show_p <- function(p) ifelse(is.finite(p), paste0("$", format_p(p), "$"), "--")
# Main table: bootstrap SEs are used for all inference.
boot_rows <- vapply(seq_len(nrow(report)), function(i) {
  r <- report[i, ]
  paste0(paste(row_labels(i)[1], row_labels(i)[2], sprintf("%.4f", r$Exp_beta),
               sprintf("%.4f", r$Bootstrap_SE_beta),
               sprintf("(%.3f-%.3f)", r$Bootstrap_Lower_95, r$Bootstrap_Upper_95),
               sprintf("%.4f", r$Bootstrap_CI_length),
               show_p(r$Bootstrap_P_value),
               r$Bootstrap_success, sep = " & "), " \\\\")
}, character(1))
writeLines(c("% Generated by analysis/run_poplar_analysis.R", "\\begin{table}[htbp]\\centering",
  paste0("\\caption{POPLAR overall survival at 20 months, with inference based on the subject-level ",
    "bootstrap for every method. Each of ", B, " resamples repeats the censoring model, quartile ",
    "groups, pseudo-values, weights and fit. Intervals and $P$ values are Wald type, using the ",
    "bootstrap SE of the coefficient; intervals and lengths are on the exponentiated scale. ",
    "Success is the number of resamples in which the method could be fitted; only these are used.}"),
  "\\label{tab:real-data-results}",
  "\\resizebox{\\linewidth}{!}{\\begin{tabular}{llrrrrrr}\\toprule",
  "Method & Term & $\\exp(\\hat\\beta)$ & Bootstrap SE & 95\\% CI & Length & $P$ & Success \\\\",
  "\\midrule", boot_rows, "\\bottomrule\\end{tabular}}\\end{table}"), file.path(tables_dir, "table3.tex"))
# Supplementary table: analytic against bootstrap SE.
supp_rows <- vapply(seq_len(nrow(report)), function(i) {
  r <- report[i, ]
  paste0(paste(row_labels(i)[1], row_labels(i)[2], sprintf("$%.4f$", round(r$Beta, 4) + 0),
               sprintf("%.4f", r$SE), sprintf("%.4f", r$Bootstrap_SE_beta),
               sprintf("$%.1f$", round(100 * (r$SE / r$Bootstrap_SE_beta - 1), 1) + 0),
               show_p(r$P_value), show_p(r$Bootstrap_P_value),
               r$Bootstrap_success, sep = " & "), " \\\\")
}, character(1))
writeLines(c("% Generated by analysis/run_poplar_analysis.R", "\\begin{table}[htbp]\\centering",
  paste0("\\caption{POPLAR overall survival at 20 months: analytic and bootstrap standard errors of ",
    "$\\hat\\beta$. The bootstrap repeats every estimation step in ", B, " subject-level resamples. ",
    "Difference: relative difference of the analytic from the bootstrap standard error. $P$ values ",
    "are Wald type. Success is the number of resamples in which the method could be fitted. For ",
    "PO-GS-QC and GMM-POGS-QC the analytic standard error treats the estimated strata as fixed.}"),
  "\\label{tab:supp-poplar-se}",
  "\\resizebox{\\linewidth}{!}{\\begin{tabular}{llrrrrrrr}\\toprule",
  " & & & \\multicolumn{2}{c}{SE} & & \\multicolumn{2}{c}{$P$} & \\\\",
  "\\cmidrule(lr){4-5}\\cmidrule(lr){7-8}",
  "Method & Term & $\\hat\\beta$ & Analytic & Bootstrap & Difference (\\%) & Analytic & Bootstrap & Success \\\\",
  "\\midrule", supp_rows, "\\bottomrule\\end{tabular}}\\end{table}"),
  file.path(tables_dir, "supp_table3.tex"))
if (is.null(boot$failures)) boot$failures <- data.frame(Draw=integer(), Method=character(), Reason=character())
write.csv(boot$failures, "bootstrap_failures.csv", row.names = FALSE)
if (any(boot$success < B)) warning("Review failed bootstrap fits before interpreting SEs")
desc <- function(index, label) {
  z <- dat[index, ]
  data.frame(Stratum = label, N = nrow(z), Death_before_tau = sum(z$time < tau & z$status == 1),
             Censored_before_tau = sum(censor_event(z$time, z$status, tau)),
             At_risk_at_tau = sum(z$time >= tau), Death_exact_tau = sum(z$time == tau & z$status == 1))
}
grp <- fit_methods$qc_group
descriptives <- rbind(desc(rep(TRUE, nrow(dat)), "All"),
   do.call(rbind, lapply(sort(unique(grp)), function(g) desc(grp == g, paste0("QC",g)))))
write.csv(descriptives, "poplar_descriptives.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "sessionInfo.txt")

method_table_rounded <- round_numeric_cols(method_table, 4)

cat("\n============================================================\n")
cat("Full method comparison table\n")
cat("============================================================\n")
print(method_table_rounded, row.names = FALSE)

treatment_effect_table <- method_table_rounded[
  method_table_rounded$Variable == "Atezolizumab vs. docetaxel",
]

cat("\n============================================================\n")
cat("Treatment effect table\n")
cat("============================================================\n")
print(treatment_effect_table, row.names = FALSE)

average_AH_table <- make_average_subject_AH_table(
  fit_obj = fit_methods,
  dat = dat,
  selected_covariates = selected_covariates
)

average_AH_table_rounded <- round_numeric_cols(average_AH_table, 4)

cat("\n============================================================\n")
cat("Average-subject AH table\n")
cat("============================================================\n")
print(average_AH_table_rounded, row.names = FALSE)

# ============================================================
# 9. Save outputs
# ============================================================

write.csv(
  risk_set_table,
  paste0(output_prefix, "_risk_set_", run_id, ".csv"),
  row.names = FALSE
)

write.csv(
  cox_table,
  paste0(output_prefix, "_cox_reference_", run_id, ".csv"),
  row.names = FALSE
)

write.csv(
  ph_check_table,
  paste0(output_prefix, "_ph_check_", run_id, ".csv"),
  row.names = FALSE
)

write.csv(
  censoring_check_table,
  paste0(output_prefix, "_censoring_check_", run_id, ".csv"),
  row.names = FALSE
)

write.csv(
  method_table_rounded,
  paste0(output_prefix, "_full_method_table_", run_id, ".csv"),
  row.names = FALSE
)

write.csv(
  treatment_effect_table,
  paste0(output_prefix, "_treatment_effect_table_", run_id, ".csv"),
  row.names = FALSE
)

write.csv(
  average_AH_table_rounded,
  paste0(output_prefix, "_average_AH_table_", run_id, ".csv"),
  row.names = FALSE
)

message("Aggregate results saved to ", getwd())
message("table3.tex and supp_table3.tex written to ", tables_dir)
