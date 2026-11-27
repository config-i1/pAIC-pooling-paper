# The Good, the Bad, and the Ugly: A Distributional Approach to Forecast Pooling — replication code

Ivan Svetunkov (Lancaster University) and Nikolaos Kourentzes.
*International Journal of Production Research* (manuscript IJPR-2926, revision 1).

Repository: `<GITHUB-URL>`

This repository holds the data, code and saved results needed to reproduce every table and every
empirical figure of the paper (Sections 5 and 6) and of its Supplementary Material, plus the
analyses reported only in the response to the reviewers. The pooling method forms a pool of the
candidate models that a Nemenyi/MCB test on the per-observation pAICc (qpAICc across model
families) cannot tell apart from the best one, and combines the pooled forecasts.

TODO (authors): choose a licence and add a `LICENSE` file.

## Layout

```
R/             shared code only (sourced by the scripts; no script parses another one)
  paths.R              file locations: dataPath(), resultsPath(), tablePath(), figurePath()
  pooling-functions.R  candidate models, fitting, qpAICc, pooling test, seven combination methods,
                       poolingExperiment(), buildDatasets(), nCores()
  metrics-functions.R  RMSSE, SAME and text summary of one results file (analyseDataset())
  table-functions.R    formatting, accuracy summaries with clustered CIs (accuracyTable())
  alpha-functions.R    studentised range tail, critical value and pool at any significance level
data/          data-preparation scripts and data files
experiments/   one folder per experiment, each with its scripts and a README.md
  01-accuracy/                 model fitting, pools, combinations; RMSSE and SAME
  02-theory-check/             theory-to-data check (response letter only)
  03-dependence-corrections/   sk-corrected pools, plain/hac/sk comparison, size of corrected tests
  04-significance-level/       pooling test over the significance level (Figures 5, 6)
  05-pool-statistics/          pool sizes and IC weights (Table 3)
  06-capacity-planning/        capacity planning (Table 6, Figure 7)
  07-simulation/               Monte Carlo study (Supplementary Material, Tables S1-S5)
  08-response-letter/          statistics used only in the response letter
  09-tables-figures/           accuracy tables and Nemenyi figure of the paper
results/       saved results, one subfolder per experiment, plus
  tables/                      generated LaTeX tables
  figures/                     generated figures
run-all.sh     runs everything in order
```

All scripts are run from the repository root (`Rscript experiments/<folder>/<script>.R`); every file
path goes through `R/paths.R`, which also creates missing output folders.

## Requirements

Results were produced with R 4.6.1 on Ubuntu 26.04 (OpenBLAS 0.3.32) and these packages:

| Package | Version | Notes |
|---|---|---|
| greybox | 2.0.10 | **required** (>= 2.0.10, checked at start-up): `rmcb(correction="hac")`, `pAICc`, `qpAICc`. From GitHub `config-i1/greybox` |
| smooth | 4.6.0.41001 | `adam()`, `msarima()`, `ces()`. Development version of 4.6.0 from GitHub `config-i1/smooth` (master, commit 8a5fbbb3) |
| tsutils | 0.9.4 | `theta()` |
| nloptr | 2.2.1 | optimiser used by smooth |
| Tcomp | 1.0.1 | tourism competition data (depends on Mcomp 2.8) |
| data.table | 1.18.4 | data preparation |
| zoo | 1.9-0 | |
| foreach | 1.5.2 | |
| doMC | 1.3.8 | parallel backend (fork-based: Linux/macOS) |

```r
install.packages(c("tsutils", "Tcomp", "data.table", "zoo", "foreach", "doMC", "remotes"))
remotes::install_github("config-i1/greybox")
remotes::install_github("config-i1/smooth")
```

Other versions of smooth/greybox may change the estimates slightly; bit-identical reproduction is
guaranteed only with the versions above.

## How to run

```bash
bash run-all.sh                    # everything from the processed data, without the simulation
RUN_SIMULATION=1 bash run-all.sh   # also the Monte Carlo study of the Supplementary Material
RUN_DATA=1 bash run-all.sh         # also rebuild data/*.Rdata first
```

To redraw only the tables and figures from the saved results (seconds, no model fitting):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript experiments/09-tables-figures/01-tables-figures.R
Rscript experiments/09-tables-figures/02-nemenyi-figure.R
Rscript experiments/06-capacity-planning/capacity-planning.R
Rscript experiments/05-pool-statistics/pool-stats.R
ALPHA_LOGIT_REFIT=0 Rscript experiments/04-significance-level/02-alpha-path-logit.R
Rscript experiments/07-simulation/02-supplement-tables.R
```

Environment:

* `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` must be set before R starts (one BLAS
  thread per worker); the parallel scripts stop otherwise. `run-all.sh` sets them.
* `NCORES`: number of parallel workers of the fitting scripts (default `detectCores() - 2`, at most
  30). Peak use is `NCORES` worker processes plus one parent. The results do not depend on it.
* `MAIN_CORRECTION=none|hac|sk`: pooling test of the main results (default `none`, the plain Nemenyi
  test as in the paper).

Approximate run times with 30 workers (AMD Ryzen 9 3950X, 16 cores / 32 threads):

| Step | Time |
|---|---|
| data preparation | < 1 min per dataset |
| 01 accuracy (3 datasets x 2 corrections), metrics | about 5 min + 1-2 min |
| 02 theory check | about 2 min |
| 03 sk correction and comparison | about 3 min |
| 04 significance level | about 3 min + 1-5 min (single core) |
| 05, 06, 08, 09 | < 1 min each |
| 07 simulation (optional) + size of corrected tests + supplement tables | about 25 min + 2 min + < 1 min |
| Total | about 20 min without the simulation, about 50 min with it |

With a single worker the fitting steps take roughly 15-30 times longer.

## Map from the paper to the code

| Paper | Label | Output file | Script |
|---|---|---|---|
| Table 1: ARIMA specifications | `tab:arimalist` | (text) `arimaOrders` in `R/pooling-functions.R` | - |
| Table 2: RMSSE, Eurostat | `tab:mainRMSSE` | `results/tables/revision-main-RMSSE.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Table 3: pools and IC weights | `tab:pools` | `results/tables/revision-pools.tex` | `experiments/05-pool-statistics/pool-stats.R` |
| Table 4: SAME, Eurostat | `tab:mainSAME` | `results/tables/revision-main-SAME.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Table 5: robustness (HAC correction; pre-COVID) | `tab:robust` | `results/tables/revision-robust.tex` | `experiments/09-tables-figures/01-tables-figures.R` |
| Table 6: capacity planning | `tab:capacity` | `results/tables/revision-capacity.tex` | `experiments/06-capacity-planning/capacity-planning.R` |
| Figure 4: Nemenyi tests of RMSSE (ETS / ARIMA / across families) | `fig:NemenyiMain` | `results/figures/revision-Nemenyi.pdf` | `experiments/09-tables-figures/02-nemenyi-figure.R` |
| Figure 5: accuracy and pool size against alpha, corrections marked | `fig:alphaPath` | `results/figures/revision-alpha-path.pdf` | `experiments/04-significance-level/02-alpha-path-logit.R` |
| Figure 6: the whole range from all models to selection | `fig:alphaPathFull` | `results/figures/revision-alpha-path-extended.pdf` | `experiments/04-significance-level/02-alpha-path-logit.R` |
| Figure 7: capacity planning | `fig:CompetitionCapacity` | `results/figures/revision-capacity.pdf` | `experiments/06-capacity-planning/capacity-planning.R` |
| Supplementary Table S1: size of the pooling test | `tab:S-size` | `results/tables/supplement-size.tex` | `experiments/07-simulation/02-supplement-tables.R` (from `experiments/03-dependence-corrections/03-hac-bandwidth.R size`) |
| Supplementary Tables S2-S5: pools, accuracy, regret, theory check with known DGPs | `tab:S-pools`, `tab:S-accuracy`, `tab:S-regret`, `tab:S-theory` | `results/tables/supplement-{pools,accuracy,regret,theory}.tex` | `experiments/07-simulation/02-supplement-tables.R` (from `experiments/07-simulation/01-simulation.R`) |
| Numbers quoted in the text | - | `results/*/summary-*.txt`, `alpha-equivalence.txt`, `pool-stats.txt`, `summary-simulation.txt`, console output of the table scripts | as listed in each experiment README |

Figures 1-3 (`fig:combExample`, `fig:AirPassngersPointLik`, `fig:aic_point`) are illustrations of
Sections 2-3; no script for them is included.

Some captions of the tables inlined in the paper were shortened or extended by hand after generation
(e.g. Table 3); the numbers are those written by the scripts.

### Results reported only in the response to the reviewers

| Analysis | Comment | Output | Script |
|---|---|---|---|
| Pre-COVID window | R1.E1 | `results/01-accuracy/*-eurostatPreCOVID*`, Table 5 | `experiments/01-accuracy` |
| Tourism competition data | R1.E2, R1.M7 | `results/tables/revision-tourism.tex` | `experiments/01-accuracy`, `experiments/09-tables-figures/01-tables-figures.R` |
| Theory-to-data check and its base rate | R1.M1 | `results/02-theory-check/`, `results/tables/revision-theory.tex` | `experiments/02-theory-check` |
| Plain test at the level alpha* matching the corrected pools | R1.M2 | `results/04-significance-level/alpha-equivalence.txt` | `experiments/04-significance-level/01-alpha-path.R` |
| sk correction and plain/hac/sk comparison | R1.M2, R2.9 | `results/03-dependence-corrections/sk-compare.txt` | `experiments/03-dependence-corrections` |
| Level at which all candidates are pooled | R1.m(ii) | `results/04-significance-level/full-pool-alpha.txt`, `results/figures/full-pool-alpha.pdf` | `experiments/04-significance-level/03-full-pool-alpha.R` |
| Dispersion and tail risk of RMSSE | - | console | `experiments/08-response-letter/variability.R` |

Other generated files not used in the paper: `results/tables/revision-alpha.tex` (superseded by
Figure 5), `results/figures/revision-Nemenyi-{ETS,ARIMA,Cross}.pdf` (single panels of Figure 4),
`results/figures/revision-eurostat-Nemenyi-*.pdf` (written by `experiments/01-accuracy/02-metrics.R`),
`results/figures/revision-alpha-path-{eurostatPreCOVID,tourism}.pdf`.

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
  h = 24, used in the paper; 415 quarterly series, not used).

Evaluation datasets (`buildDatasets()` in `R/pooling-functions.R`): `eurostat` (h = 12),
`eurostatPreCOVID` (the same series, 2012-01..2019-12, h = 12) and `tourism` (h = 24).

## Notes

* Pooling tests: plain Nemenyi test (`POOL_CORRECTION=none`, no file suffix; main results),
  HAC-corrected (`-hac`) and "sk"-corrected (`-sk`) as robustness checks. A correction with long-run
  variance factor f equals the plain test at a series-specific level alpha', which
  `experiments/04-significance-level` shows empirically.
* `results/07-simulation/simulation-raw/` (intermediate fits of the Monte Carlo study, about 0.6 GB)
  is not included; `experiments/07-simulation/01-simulation.R fit` regenerates it.
* The saved results reproduce the tables in `results/tables/` byte for byte, and re-running the
  fitting scripts with the package versions above reproduces the saved `.Rdata` files.
* Not included: the earlier experiments on the M-competition, hospital and Dominick data and the
  first-submission Eurostat experiments, which are not used in the revised paper.
