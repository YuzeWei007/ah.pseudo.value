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
Sys.setenv(POPLAR_DATA_FILE=path, POPLAR_OUTPUT_DIR=out, POPLAR_BOOT_B=10)
log <- system2(file.path(R.home("bin"),"Rscript"),"analysis/run_poplar_analysis.R",
               stdout=TRUE,stderr=TRUE)
if (!is.null(attr(log,"status"))) stop(paste(tail(log,10),collapse="\n"))
d <- read.csv(file.path(out,"poplar_manuscript.csv"))
g <- read.csv(file.path(out,"poplar_descriptives.csv"))
stopifnot(nrow(d)==21, all(is.finite(d$Bootstrap_SE_beta)), all(d$Bootstrap_success==10),
  sum(d$Measure=="Baseline AH")==3, any(d$Variable=="ECOG PS (>=1 vs. 0)"),
  g$N[1]==n-1, sum(g$N[-1])==g$N[1], g$Censored_before_tau[1]==sum(x$OS[-1]<20 & x$OS.CNSR[-1]==1),
  sum(grepl(" & ",readLines(file.path(out,"poplar_manuscript.tex")),fixed=TRUE))==22,
  !any(grepl("rds$", list.files(out))))
message("Synthetic workbook and 10 full bootstrap refits passed.")
