# Recompute every reported simulation statistic from the raw estimates and SEs, and
# check that the tables are those of the run.
#   Rscript tests/verify_outputs.R [RESULTS_DIR TABLES_DIR]
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "results/simulation"
tables <- if (length(args) == 2L) args[2] else "tables"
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
  # Failures of the unreported working SE have their own stage.
  reported <- log$Stage != "working SE"
  for (j in seq_len(nrow(z))) {
    r <- z[j,]
    x <- a$beta[[r$Estimator]][, r$Parameter]
    s <- a$se[[r$Estimator]][, r$Parameter]
    est <- is.finite(x)
    ok <- est & is.finite(s) & s > 0
    stopifnot(length(x)==1000, sum(est)==r$N_est, sum(ok)==r$N_se,
              sum(reported & log$ID==id & log$Estimator==r$Estimator &
                    grepl(r$Parameter,log$Parameters,fixed=TRUE))==sum(!ok),
              abs(mean(x[est])/r$True - 1 - r$Rel_Bias)<1e-10,
              abs(sd(x[est])-r$Empirical_SD)<1e-10,
              abs(mean(s[ok])-r$Mean_SE)<1e-10,
              abs(mean(abs(x[ok]-r$True)/s[ok] <= qnorm(.975))-r$Coverage)<1e-10)
    if (!is.null(a$se_working)) {
      w <- a$se_working[[r$Estimator]][, r$Parameter]
      use <- est & is.finite(w) & w > 0
      type <- a$se_type[est, r$Estimator]
      stopifnot(sum(use)==r$N_se_working, abs(mean(w[use])-r$Mean_SE_working)<1e-10,
                all(type==r$Variance_type), identical(unname(a$status[, r$Estimator]=="ok"), unname(rowSums(is.finite(a$se[[r$Estimator]]))==4)))
    }
  }
}
# Supplementary comparison: same data sets for every column of a row.
v <- read.csv(file.path(root, "bootstrap_summary.csv"))
stopifnot(nrow(v) == 224, all(v$N_datasets == 300), all(v$B == 200))
for (id in settings$ID) {
  a <- readRDS(file.path(root, paste0("bootstrap_", id, ".rds")))
  first <- settings$Boot_seed[settings$ID == id]
  stopifnot(identical(vapply(a, `[[`, 1, "seed"), first + as.numeric(1:300)))
  for (m in unique(v$Estimator)) for (key in list(v[v$ID == id & v$Estimator == m, ])) {
    get <- function(what) t(vapply(a, function(r) r[[what]][, m], numeric(4)))
    est <- get("beta"); an <- get("analytic"); bo <- get("bootstrap")
    use <- complete.cases(est, an, bo)
    for (j in 1:4) {
      r <- key[j, ]
      hit <- function(s) mean(abs(est[use, j] - r$True) <= qnorm(.975) * s[use, j])
      stopifnot(sum(use) == r$N_used, abs(sd(est[use, j]) - r$Empirical_SD) < 1e-10,
        abs(mean(an[use, j]) - r$SE_analytic) < 1e-10, abs(mean(bo[use, j]) - r$SE_bootstrap) < 1e-10,
        abs(hit(an) - r$Coverage_analytic) < 1e-10, abs(hit(bo) - r$Coverage_bootstrap) < 1e-10)
    }
  }
}
tmp <- tempfile()
for (script in c("make_sim_tables_main.R", "make_sim_tables_supp.R")) stopifnot(
  system2(file.path(R.home("bin"), "Rscript"), c(file.path("sim-reprod", script), shQuote(root), shQuote(tmp))) == 0)
for (f in list.files(tmp)) stopifnot(identical(readLines(file.path(tmp, f)), readLines(file.path(tables, f))))
message("Verified source checksums, both summaries, the failure log and all four simulation tables.")
