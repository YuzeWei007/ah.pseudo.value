# Reproducibility Code for Average Hazard PO and Stacked GMM

The November review calls the two simulation tables Tables 2 and 3 and
the POPLAR table Table 4. In the December 17 manuscript these are
Tables 1, 2 and 3 after removal of the notation table. Script names
retain the earlier numbering. This revision generates new estimates;
it does not reproduce historical manuscript values.

The primary workflow has three entry scripts:

1. `sim-reprod/main.R` runs all simulation settings.
2. `sim-reprod/make_table2.R` creates the Model 1 table (currently Table 1).
3. `sim-reprod/make_table3.R` creates the Model 2 table (currently Table 2).

The statistical helper functions are in `R/utility.R`.

All commands below are run from the repository root.

## Repository structure

```text
.
├── README.md
├── R/
│   ├── utility.R
│   ├── fun-cox1-20261126.R
│   └── fun-ahreg-20261126.R
├── sim-reprod/
│   ├── settings.csv
│   ├── main.R
│   ├── simulation_tables.tex
│   ├── make_table2.R
│   └── make_table3.R
├── analysis/
│   └── run_poplar_analysis.R
├── tests/
│   ├── run_tests.R
│   └── testthat/
├── figures/        # PDF figures and tables from earlier runs
└── scripts/        # earlier exploratory and development scripts
```

Simulation output CSV files are not distributed in the repository.
The scripts automatically create `results/latest/` and `tables/` when
they run.

## Software requirements

The code requires R and the following packages:

```r
install.packages(c(
  "survival",
  "pseudo",
  "rootSolve",
  "eventglm",
  "openxlsx", "testthat", "withr"
))
```

`openxlsx` is required only for the POPLAR analysis and its synthetic test. The tests also
need `testthat` and `withr`.

## Tests and smoke run

```sh
Rscript tests/run_tests.R
Rscript tests/check.R
Rscript tests/synthetic_analysis.R
AH_GMM_NSIM=5 Rscript sim-reprod/main.R
```

The testthat suite includes end-to-end table generation and a single-setting reproducibility check. Set AH_GMM_TEST_REPRODUCE=true to repeat the small grid, or AH_GMM_SKIP_INTEGRATION=true to skip that integration test. The separate checks compare pseudo-values against a direct Kaplan-Meier jackknife and run a synthetic workbook with 10 bootstrap draws. No trial data are required. The smoke run writes results/B5_all, not results/latest.

## Simulation and tables

```sh
Rscript sim-reprod/main.R
Rscript sim-reprod/make_table2.R
Rscript sim-reprod/make_table3.R
Rscript tests/verify_outputs.R
```

The eight settings use seeds 2026 through 2033, as specified in sim-reprod/settings.csv. IDs 1a–1d and 2a–2d index shape 1/2 and none, independent, group-specific and covariate-dependent censoring. The seeds are new design choices; they do not preserve the original single random stream. The sample size is 300, horizon 7, B = 1,000 per setting. The Weibull scales are calculated once per PBC covariate row per setting, without random draws. The separate experimental covariate-dependent PO estimator remains disabled.

- sim-reprod/main.R sources R/utility.R, which defines the local `kmcens2()` helper and loads the two unmodified attachments: fun-cox1-20261126.R and fun-ahreg-20261126.R. No downloads or trial records are required.
- results/latest/raw_ID.rds contains estimates, SEs, censoring rates and failures for that setting. summary_ID.csv and simulation_summary_long.csv contain unrounded summaries. settings_used.csv, sources.csv, sessionInfo.txt, censoring_check.csv and failures.csv document the run.
- sim-reprod/make_table2.R → tables/table2_model1.tex and its counts CSV → current Table 1.
- sim-reprod/make_table3.R → tables/table3_model2.tex and its counts CSV → current Table 2.
- To generate the two-page preview, run `pdflatex -output-directory=tables sim-reprod/simulation_tables.tex` twice. In Overleaf, load pdflscape, graphicx and booktabs; input the two generated table environments, not the standalone wrapper.
- To run one setting: `Rscript sim-reprod/main.R 2d` → results/B1000_2d. On Unix, `AH_GMM_CORES=4 Rscript sim-reprod/main.R` parallelizes settings. Use one core on Windows. To override the first seed and shift the rest by the same offset, set AH_GMM_SEED, e.g. AH_GMM_SEED=5000. Such runs get a separate output path. Set AH_GMM_OUTPUT_DIR to an empty custom directory for a separate run. Both table makers accept input CSV and output TeX as positional arguments, e.g. `Rscript sim-reprod/make_table2.R "/my run/simulation_summary_long.csv" "/my run/model1.tex"`. Supply all four settings for that model and B >= 2. Separate concurrent processes should never share an output directory.
- Tables use RB = 100 × (average estimate − truth) / truth, ESD = empirical SD, ASE = average estimated SE, CP = coverage of 95% Wald intervals. N_est is the number of accepted estimates, N_se the number with usable SEs. Success aliases N_se for compatibility. No failure is imputed. Only active estimators are output (224 coefficient-level rows by default). Table counts are N_est/N_se, not rates. Some method comparisons use different subsets.

## Statistical conventions

Only actual losses before the horizon count in the censoring model. Events exactly at the horizon are treated as reaching the horizon for all fitted methods. With no pre-horizon censoring, AH uses KM and QC uses pooled PO. QC normally uses empirical quartiles of the Cox linear predictor; identical scores stay together and duplicate cutpoints are collapsed. Unsupported groups (no observed event before the horizon or follow-up ending before it) are logged, not silently merged.

PO and GMM start at the fitted AH coefficients. If the AH fit fails, PO alone can try a zero start; GMM requires AH. All fitted raw coefficient magnitudes must be at most 20. AH must have convergence code 0 and final squared Newton increment at most 1e-15. PO requires a maximum absolute equation residual at most 1e-6. GMM requires finite objective and BFGS convergence code 0. The existing exp(min(linear predictor, 20)) numerical guard is retained in the PO and stacked equations. SE-only failures do not remove estimates. Singular sandwich inversions are reported as failures rather than regularized.

GMM centers non-intercept columns at sample means, stacks AH then PO, fixes component scales at the sample SD at the AH start (unit fallback below 1e-6 or nonfinite), and uses one-step identity weighting on that scale. Coefficients and covariance are transformed back. Its sandwich treats constructed inputs as fixed; it is a working variance, not the fully nuisance-adjusted covariance. Standalone AH uses the updated nuisance correction.

## Restricted analysis (current Table 3, formerly Table 4)

Only run in an approved environment, with one row per participant. Never commit a workbook, logs or derived trial outputs. Check field coding against the authorized data dictionary before use, especially time units, OS.CNSR, treatment, ECOG, histology and race. Review exact 20-month ties. Missing labels are excluded, not treated as reference levels. The prespecified model must be estimable.

```sh
POPLAR_DATA_FILE="/approved/input/workbook.xlsx" POPLAR_OUTPUT_DIR="/approved/private/new-run" POPLAR_BOOT_B=1000 POPLAR_BOOT_SEED=20261126 Rscript analysis/run_poplar_analysis.R
```

By default, the workbook is read from data/41591_2018_134_MOESM3_ESM.xlsx and derived results go to a timestamped subdirectory under ~/AH_private_results, outside this repository. The sheet is POPLAR_Clinical_Data. AH-Ind uses KM, whereas QC refits a Cox model with the selected baseline covariates. The unstratified subject bootstrap draws n complete cases with replacement and repeats all steps for the three primary methods, holding the covariate list fixed. The bootstrap SE is the SD of successful log-coefficient estimates, not the SE of an exponentiated ratio. Inspect individual success counts before using results.

- poplar_manuscript.csv and poplar_manuscript.tex: three primary estimators; analytic CIs, lengths, P values, analytic and bootstrap SEs. The intercept is an AH level per month at zero covariates; other rows are ratios. For the intercept the two-sided test is against log AH = 0, not AH = 0.
- poplar_descriptives.csv: complete cases, events and censorings before month 20, risk set at 20 and exact ties overall and by fitted QC stratum. bootstrap_failures.csv: failed draws by method. The other timestamped CSVs include all seven fits, risk sets, reference checks and predicted levels at mean covariates; the latter are not marginal standardized rates.
- This release contains no trial data or real-data results. Synthetic checks are not verification of the actual trial analysis.


## Archiving a run

Keep results/latest and tables together with the source revision and the two dated R files for a private simulation handoff. Both directories are ignored by Git. Do not include any clinical data or clinical output in the simulation archive. The source checksums are relative to this repository root. The historical scripts and figures are not inputs to this workflow.
