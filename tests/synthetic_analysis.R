# A temporary synthetic workbook; never opens or requires actual POPLAR data.
library(openxlsx)
set.seed(71)
n <- 420
x <- data.frame(OS = rexp(n,0.04), OS.CNSR = rbinom(n,1,.25),
  TRT01P = sample(c("MPDL3280A","DOCETAXEL"),n,TRUE), BAGE = round(rnorm(n,60,8)),
  SEX = sample(c("F","M"),n,TRUE), HIST = sample(c("SQUAM","OTHER"),n,TRUE),
  ECOGGR = rbinom(n,1,.4), race2 = sample(c("WHITE","OTHER"),n,TRUE))
x$SEX[1] <- NA
x$OS[2] <- 20
x$OS.CNSR[2] <- 1
path <- tempfile(fileext=".xlsx")
write.xlsx(list(POPLAR_Clinical_Data=x),path)
out <- tempfile()
tables <- tempfile()   # never the tables of the real analysis
Sys.setenv(POPLAR_DATA_FILE=path, POPLAR_OUTPUT_DIR=out, POPLAR_TABLES_DIR=tables, POPLAR_BOOT_B=10)
log <- system2(file.path(R.home("bin"),"Rscript"),"analysis/run_poplar_analysis.R",
               stdout=TRUE,stderr=TRUE)
if (!is.null(attr(log,"status"))) stop(paste(tail(log,10),collapse="\n"))
d <- read.csv(file.path(out,"poplar_results.csv"))
g <- read.csv(file.path(out,"poplar_descriptives.csv"))
stopifnot(nrow(d)==21, all(is.finite(d$Bootstrap_SE_beta)), all(d$Bootstrap_success==10),
  sum(d$Measure=="Baseline AH")==3, any(d$Variable=="ECOG PS (>=1 vs. 0)"),
  g$N[1]==n-1, sum(g$N[-1])==g$N[1], g$Censored_before_tau[1]==sum(x$OS[-1]<20 & x$OS.CNSR[-1]==1),
  setequal(list.files(tables), c("table3.tex", "supp_table3.tex")),
  !any(grepl("rds$", list.files(c(out, tables)))))
# Analytic and bootstrap inference each use their own SE.
stopifnot(isTRUE(all.equal(d$Lower_95, exp(d$Beta - qnorm(.975) * d$SE))),
  isTRUE(all.equal(d$Bootstrap_Lower_95, exp(d$Beta - qnorm(.975) * d$Bootstrap_SE_beta))),
  isTRUE(all.equal(d$Bootstrap_P_value, 2 * pnorm(-abs(d$Beta / d$Bootstrap_SE_beta)))))
main <- readLines(file.path(tables, "table3.tex"))
supp <- readLines(file.path(tables, "supp_table3.tex"))
body <- function(x) x[grepl("^(PO-GS-QC|AH-Ind|GMM-POGS-QC|) & ", x) & !grepl("multicolumn", x)]
cell <- function(x, k) trimws(vapply(strsplit(body(x), " & ", fixed=TRUE), `[`, "", k))
stopifnot(length(body(main))==21, length(body(supp))==21, !any(grepl("working", c(main, supp))),
  identical(cell(main, 4), sprintf("%.4f", d$Bootstrap_SE_beta)),
  identical(cell(supp, 4), sprintf("%.4f", d$SE)),
  identical(cell(supp, 5), sprintf("%.4f", d$Bootstrap_SE_beta)))
# The analytic SE of the QC fit is the corrected one, recomputed here from the data.
project_dir <- normalizePath(".")
source("R/utility.R"); source("R/variance_correction.R")
suppressPackageStartupMessages({library(pseudo); library(rootSolve)})
z <- x[-1, ]
time <- pmin(z$OS, 20)
event <- as.integer(z$OS < 20 & z$OS.CNSR == 0)
b <- d$Beta[d$Method == "PO-GS-QC"]
Z <- cbind(1, z$TRT01P=="MPDL3280A", z$BAGE, z$SEX=="M", z$HIST=="SQUAM", z$ECOGGR>=1, z$race2=="WHITE") + 0
colnames(Z) <- paste0("z", 0:6)
g <- qc_strata(z$OS, 1 - z$OS.CNSR, 20, as.data.frame(Z[, -1]))
po <- get_PO_group_specific(time, event, 20, g)
se <- PO_corrected_se(b, Z, po, PO_moment_IF_at_beta(b, Z, time, event, 20, po, g)$total)
stopifnot(max(abs(se / d$SE[d$Method == "PO-GS-QC"] - 1)) < 1e-6,
  max(abs(fit_PO_with_se(Z, po, b)$se / d$SE[d$Method == "PO-GS-QC"] - 1)) > 1e-4)
message("Synthetic workbook and 10 full bootstrap refits passed.")
