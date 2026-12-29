# Run from the repository root with Rscript tests/check.R.
library(survival)
project_dir <- normalizePath(".")
source("R/utility.R")
x <- c(1,2,2,1,3,4,4,3,5,5,5,5)
stopifnot(identical(censor_event(c(2,3,5,6), c(0,1,0,0), 5), c(1L,0L,0L,0L)),
  all(qc_strata(c(2,5,6), c(1,0,1), 5, data.frame(a=1:3)) == 1),
  kmcens2(c(2,4,5), c(1,1,1),5)$ipcw[3] == 1,
  identical(risk_groups(x), rev(risk_groups(rev(x)))),
  !is.null(attempt(check_ah(list(convergence_information=list(convergence=0,qq=1)),1))$error))
s <- summ_one(matrix(c(1,3),2),matrix(c(NA,1),2), c(a=1), "test", data.frame(ID="t"), 1.96)
stopifnot(s$N_est == 2, s$N_se == 1, s$Estimate == 2, s$Coverage == 0)
set.seed(93)
w <- cbind(x=rnorm(170),y=rnorm(170))
tt <- pmin(rexp(170), 1)
dd <- as.numeric(tt < 1 & runif(170) < 0.5)
a <- safe_ahreg_call(tt,dd,w,1,w)
b <- safe_ahreg_call(tt,dd,w,1,sweep(w,2,c(4,-2),"+"))
cox <- a$fit$ipcw_information
stopifnot(max(abs(a$se-b$se)) < 1e-8,
          max(abs(cox$eta_beta_i/length(tt)-residuals(cox$fit,type="dfbeta"))) < 1e-7)
message("tau, ties, convergence, counts, Cox dfbeta and shift checks passed.")
