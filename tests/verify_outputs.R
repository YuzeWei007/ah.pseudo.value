# Recompute every reported statistic from raw estimates and SEs.
root <- "results/latest"
d <- read.csv(file.path(root, "simulation_summary_long.csv"))
settings <- read.csv("sim-reprod/settings.csv")
log <- read.csv(file.path(root, "failures.csv"))
src <- read.csv(file.path(root, "sources.csv"))
stopifnot(all(tools::md5sum(src$File) == src$MD5), nrow(d) == 224,
          !anyDuplicated(d[c("ID", "Estimator", "Parameter")]), all(d$nsim == 1000))
for (id in settings$ID) {
  a <- readRDS(file.path(root, paste0("raw_",id,".rds")))
  z <- d[d$ID == id,]
  stopifnot(nrow(z)==28, all(z$Seed==settings$Seed[settings$ID==id]),
            sum(log$ID==id)==NROW(a$failures))
  for (j in seq_len(nrow(z))) {
    r <- z[j,]
    x <- a$beta[[r$Estimator]][, r$Parameter]
    s <- a$se[[r$Estimator]][, r$Parameter]
    est <- is.finite(x)
    ok <- est & is.finite(s) & s > 0
    stopifnot(length(x)==1000, sum(est)==r$N_est, sum(ok)==r$N_se,
              sum(log$ID==id & log$Estimator==r$Estimator &
                    grepl(r$Parameter,log$Parameters,fixed=TRUE))==sum(!ok),
              abs(mean(x[est])/r$True - 1 - r$Rel_Bias)<1e-10,
              abs(sd(x[est])-r$Empirical_SD)<1e-10,
              abs(mean(s[ok])-r$Mean_SE)<1e-10,
              abs(mean(abs(x[ok]-r$True)/s[ok] <= qnorm(.975))-r$Coverage)<1e-10)
  }
}
for (k in 1:2) {
  base <- sprintf("tables/table%d_model%d",k+1,k)
  counts <- read.csv(paste0(base,"_counts.csv"))
  z <- d[d$Model==paste("Model",k), names(counts)]
  stopifnot(nrow(counts)==112, nrow(merge(z,counts))==112)
  tmp <- tempfile(fileext=".tex")
  status <- system2(file.path(R.home("bin"),"Rscript"),
    c(sprintf("sim-reprod/make_table%d.R",k+1),file.path(root,"simulation_summary_long.csv"),shQuote(tmp)))
  stopifnot(status==0, identical(readLines(tmp),readLines(paste0(base,".tex"))))
}
message("Verified source checksums, 224 summary rows, log, counts and both tables.")
