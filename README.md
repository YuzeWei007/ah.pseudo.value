# Reproducibility Code for Average Hazard PO and Stacked GMM

Run all commands from the repository root.

## Repository structure

```text
.
├── R/                      # estimators, standard errors, simulation helpers
├── sim-reprod/
│   ├── settings.csv        # the eight simulation settings and their seeds
│   ├── main.R              # runs all simulations
│   ├── make_sim_tables_main.R
│   └── make_sim_tables_supp.R
├── analysis/
│   └── run_poplar_analysis.R
├── tests/
├── figures/, scripts/      # earlier work, not used here
├── results/simulation/     # created by main.R
└── tables/                 # created by the table and POPLAR scripts
```

## Requirements

R with these packages (`openxlsx` is only for POPLAR, `testthat` and `withr` only for the tests):

```r
install.packages(c("survival", "pseudo", "rootSolve", "eventglm", "openxlsx", "testthat", "withr"))
```

## Tests and smoke run

```sh
Rscript tests/run_tests.R
Rscript tests/check.R
Rscript tests/synthetic_analysis.R
AH_GMM_NSIM=5 AH_GMM_BOOT_B=10 Rscript sim-reprod/main.R
```

The tests need no trial data. The smoke run writes to `results/B5_all`.

## Simulation and tables

```sh
AH_GMM_CORES=10 Rscript sim-reprod/main.R
Rscript sim-reprod/make_sim_tables_main.R
Rscript sim-reprod/make_sim_tables_supp.R
Rscript tests/verify_outputs.R
```

`main.R` runs 1000 replications per setting for Tables 1 and 2. For the supplementary tables it then compares analytic and bootstrap standard errors on 300 further data sets per setting, with 200 resamples each. The full run took about 65 minutes with 10 cores on an Apple silicon laptop, of which about 12 minutes were the main simulation. `AH_GMM_CORES` applies to the bootstrap part and does not change the results; use 1 on Windows. The other options are listed at the top of the script.

The POPLAR tables need an authorized copy of the trial workbook. Aggregate results go to a directory outside the repository; only the two LaTeX tables are written to `tables/`.

```sh
POPLAR_DATA_FILE="/path/to/workbook.xlsx" POPLAR_OUTPUT_DIR="/private/output" Rscript analysis/run_poplar_analysis.R
```

| Table | File | Script |
| --- | --- | --- |
| Table 1 (Model 1) | `tables/table1.tex` | `make_sim_tables_main.R` |
| Table 2 (Model 2) | `tables/table2.tex` | `make_sim_tables_main.R` |
| Table 3 (POPLAR) | `tables/table3.tex` | `run_poplar_analysis.R` |
| Supplementary Table 1 (Model 1) | `tables/supp_table1.tex` | `make_sim_tables_supp.R` |
| Supplementary Table 2 (Model 2) | `tables/supp_table2.tex` | `make_sim_tables_supp.R` |
| Supplementary Table 3 (POPLAR) | `tables/supp_table3.tex` | `run_poplar_analysis.R` |

The tables use the LaTeX packages `booktabs`, `graphicx`, `longtable` and `pdflscape`.
