# The Good, the Bad, and the Ugly: A Distributional Approach to Forecast Pooling — replication code

Ivan Svetunkov (Lancaster University) and Nikolaos Kourentzes.
*International Journal of Production Research* (manuscript IJPR-2926).

Repository: <https://github.com/config-i1/pAIC-pooling-paper>

This repository holds the data and code needed to reproduce every table and every empirical figure
of the paper (Sections 5 and 6) and of its Supplementary Material. The pooling method forms a pool of
the candidate models that a Nemenyi/MCB test cannot tell apart from the best one, and combines the
pooled forecasts. Two inputs of the test are compared: the per-observation pAICc (qpAICc across model
families), and the mean squared error of rolling-origin validation forecasts (origins as blocks).

Licence: [CC BY 4.0](LICENSE).

## Layout

```
R/             shared code only (sourced by the scripts)
  paths.R              file locations: dataPath(), resultsPath(), tablePath(), figurePath()
  pooling-functions.R  candidate models, fitting, rolling-origin validation errors, qpAICc, pooling
                       test, ten combination methods, poolingExperiment(), buildDatasets(), nCores()
  metrics-functions.R  RMSSE, SAME and text summary of one results file (analyseDataset())
data/          data-preparation scripts and data files
experiments/   one folder per experiment, each with its scripts and a README.md
  01-accuracy/                 model fitting, pools, combinations; RMSSE and SAME
  03-dependence-corrections/   long-run variance estimators of the corrected test (Supplement S1)
  06-capacity-planning/        capacity planning (Section 6)
  07-simulation/               Monte Carlo study (Supplementary Material, Tables S1-S5)
  09-tables-figures/           accuracy tables, sensitivity figures, supplementary tables
results/       generated results, one subfolder per experiment, plus
  tables/                      generated LaTeX tables (with PDF/PNG previews)
  figures/                     generated figures
run-all.sh     runs everything in order
```

All scripts are run from the repository root (`Rscript experiments/<folder>/<script>.R`); every file
path goes through `R/paths.R`, which also creates missing output folders.

## Requirements

R (>= 4.5) and the following CRAN packages:

| Package | Version | Notes |
|---|---|---|
| greybox | 2.0.12 | **required** >= 2.0.10 (checked at start-up): `rmcb(correction="hac")`, `pAICc` |
| smooth | 4.5.2 | `adam()`, `msarima()`, `ces()` |
| tsutils | 0.9.5 | `theta()` |
| nloptr | 2.2.1 | optimiser used by smooth |
| Tcomp | 1.0.1 | tourism competition data (depends on Mcomp) |
| Mcomp | 2.8 | M3 competition data |
| data.table, zoo | 1.18.6.1, 1.9-1 | data preparation |
| foreach | 1.5.2 | |
| doMC / doParallel | 1.3.8 / 1.0.17 | parallel backend: doMC (fork-based) on Linux/macOS, doParallel on Windows |
| RColorBrewer | 1.1-3 | figure colours |

```r
install.packages(c("greybox", "smooth", "tsutils", "Tcomp", "Mcomp", "data.table", "zoo", "foreach",
                   "doMC", "doParallel", "RColorBrewer"))
```

The pooling test and the models are also available in Python: `greybox` 1.0.12 and `smooth` 1.3.0 on PyPI.

Other versions of smooth/greybox may change the estimates slightly.

## How to run

```bash
bash run-all.sh                    # everything from the processed data
RUN_DATA=1 bash run-all.sh         # also rebuild data/*.Rdata first
RUN_SIMULATION=1 bash run-all.sh   # also the Monte Carlo study of the Supplementary Material
```

Environment:

* `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` must be set before R starts (one BLAS
  thread per worker); the fitting script stops otherwise. `run-all.sh` sets them.
* `NCORES`: number of parallel workers (default `detectCores() - 2`, at most 30). The results do not
  depend on it.
* `POOL_METHOD=validation|ic`: input of the pooling test in `01-fit-models.R` (default
  `validation`; `ic` writes files with the suffix `-ic`). `run-all.sh` runs both.
* `POOL_CORRECTION=none|hac`: plain Nemenyi test (default) or HAC-corrected test (suffix `-hac`).
* `VAL_ORIGINS`, `VAL_HORIZON`: override the validation design of `buildDatasets()` (25 origins of
  12-step forecasts; 13 origins for M3).

Approximate run times with 30 workers (AMD Ryzen 9 9950X, 16 cores / 32 threads, Windows, R 4.5.3):

| Step | Time |
|---|---|
| data preparation (`RUN_DATA=1`) | < 1 min per dataset |
| 01 validation pools: eurostat, tourism, m3, eurostatPreCOVID, eurostat HAC | 6.5, 7.6, 12.8, 5.6, 6.4 min (about 39 min) |
| 01 pAICc/qpAICc pools: the same five runs | 0.3-1.2 min each (about 3 min) |
| 01 metrics | 1-2 min |
| 06 capacity planning | < 1 min |
| 09 tables (`01`, `03`) | < 1 min each |
| 09 pool sensitivity (`02`, refits the final models) | about 7 min |
| Total without the simulation | about 55 min |
| 07 simulation (`RUN_SIMULATION=1`): `01-simulation.R`, `03-hac-bandwidth.R`, `02-supplement-tables.R` | about 14 min + 1.5 min + < 1 min |

The validation pools refit every candidate model at each origin (26 fits per model and series), which
is why they take much longer than the pAICc/qpAICc pools.

## Map from the paper to the code

| Paper | Label | Output file | Script |
|---|---|---|---|
| Table 3: accuracy, Eurostat | `tab:validationCombined-eurostat` | `results/tables/validation-combined-eurostat.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Table 4: accuracy, Eurostat pre-COVID | `tab:validationCombined-eurostatPreCOVID` | `results/tables/validation-combined-eurostatPreCOVID.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Table 5: accuracy, all series | `tab:validationCombined-all` | `results/tables/validation-combined-all.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Table B.7: accuracy, Eurostat, HAC-corrected test | `tab:validationCombined-eurostat-hac` | `results/tables/validation-combined-eurostat-hac.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Figures 4 and 5: sensitivity to the level of the Nemenyi test | `fig:validationSensIC`, `fig:validationSensVal` | `results/figures/validation-sens-eurostat-{ic,validation}.pdf` | `experiments/09-tables-figures/02-pool-sensitivity.R` |
| Table 6: capacity planning | `tab:capacity` | `results/tables/validation-capacity-combined.tex` | `experiments/06-capacity-planning/capacity-planning.R` |
| Figure 6: capacity planning | `fig:CompetitionCapacity` | `results/figures/validation-capacity-combined.pdf` | `experiments/06-capacity-planning/capacity-planning.R` |
| Supplementary Table S1: size of the pooling test | `tab:S-size` | `results/tables/supplement-size.tex` | `experiments/07-simulation/02-supplement-tables.R` (from `experiments/03-dependence-corrections/03-hac-bandwidth.R size`) |
| Supplementary Tables S2-S5: pools, accuracy, regret, Condition (16) with known DGPs | `tab:S-pools`, `tab:S-accuracy`, `tab:S-regret`, `tab:S-theory` | `results/tables/supplement-{pools,accuracy,regret,theory}.tex` | `experiments/07-simulation/02-supplement-tables.R` (from `experiments/07-simulation/01-simulation.R`) |
| Supplementary Tables S6-S7: accuracy, tourism and M3 | `tab:validationCombined-tourism`, `tab:validationCombined-m3` | `results/tables/validation-combined-{tourism,m3}.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Supplementary Tables S8-S11: relative RMSSE and win rates | `tab:validationRelative-{eurostat,tourism,m3,all}` | `results/tables/validation-relative-{eurostat,tourism,m3,all}.tex` | `experiments/09-tables-figures/03-relative-tables.R` |
| Supplementary Table S12: standard errors of Table 6 | `tab:capacity-se` | `results/tables/validation-capacity-combined-se.tex` | `experiments/06-capacity-planning/capacity-planning.R` |
| Numbers quoted in the text | - | `results/01-accuracy/summary-*.txt`, console output of the scripts | `experiments/01-accuracy/02-metrics.R` |

Figures 1-3 are illustrations of Sections 3-4, and Tables 1-2 describe the data and the ARIMA models; no script for them is included. Some captions were
edited by hand after generation; the numbers are those written by the scripts.

## Data

* **Eurostat**, *Nights spent at tourist accommodation establishments - monthly data* (dataset
  `tour_occ_nim`), unit NR (number of nights). `data/tour_occ_nim_NR_raw.csv` is the snapshot
  downloaded on 2026-10-13 from
  `https://ec.europa.eu/eurostat/api/dissemination/sdmx/2.1/data/tour_occ_nim/M..NR..?format=SDMX-CSV&compressed=false`.
  `data/prepare-eurostat.R` downloads it again only if the file is missing; Eurostat revises and
  extends the data, so a fresh download will in general differ from the snapshot. It keeps the
  series without supranational aggregates, missing values, zeros or duplicates over 2012-01..2026-05:
  357 series x 173 months (`data/eurostatDataZoo.Rdata`). `data/eurostat-series-ids.csv` lists them
  (`series_id` = `c_resid|nace_r2|geo`: country of residence of the guests, accommodation type
  (NACE Rev. 2), reporting country). Licence: reuse with acknowledgement, "Source: Eurostat"
  (Commission Decision 2011/833/EU, https://ec.europa.eu/eurostat/about-us/policies/copyright).
* **Tourism forecasting competition** (Athanasopoulos, Hyndman, Song and Wu, 2011, *International
  Journal of Forecasting* 27(3), 822-844), from the R package `Tcomp` (CRAN, GPL-3).
  `data/prepare-tourism.R` applies the same filters: `data/tourismData.Rdata` (305 monthly series,
  the competition used h = 24; here the last 12 months are the test set; 415 quarterly series, not used).
* **M3 competition** (Makridakis and Hibon, 2000, *International Journal of Forecasting* 16(4),
  451-476), the 1428 monthly series of the R package `Mcomp` (CRAN), read directly by
  `buildDatasets()`; training and test parts joined, the last 12 months as test set.

Evaluation datasets (`buildDatasets()` in `R/pooling-functions.R`): `eurostat` (357 series, h = 12),
`eurostatPreCOVID` (the same series, 2012-01..2019-12, h = 12), `tourism` (305 monthly series, last 12
months as test set) and `m3` (1428 monthly M3 series from the `Mcomp` package, h = 12).
