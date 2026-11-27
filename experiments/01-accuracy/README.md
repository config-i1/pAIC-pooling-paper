# 01 Forecast accuracy (Section 5)

Fits all candidate models (15 ETS, 16 seasonal ARIMA in state-space form, CES, Theta) to every
series once, forms the pools with the Nemenyi/MCB test at alpha = 0.01, 0.05, 0.10, 0.25 and computes
the seven combination methods (IC Selection, IC Weights, Mean, Median, Pool Mean, Pool Median,
Pool IC Weights) for the ETS, ARIMA and cross-family (qpAICc) experiments. Then computes RMSSE and SAME.

Datasets: `eurostat` (357 series, 2012-01..2026-05, h = 12), `eurostatPreCOVID` (same series,
2012-01..2019-12, h = 12), `tourism` (305 monthly series of the tourism competition, h = 24).
Each is run with the plain Nemenyi test (`POOL_CORRECTION=none`, main results, no suffix) and with the
HAC-corrected test (`POOL_CORRECTION=hac`, suffix `-hac`, robustness).

Supports: Tables 2 (`tab:mainRMSSE`), 4 (`tab:mainSAME`), 5 (`tab:robust`, pre-COVID and HAC columns),
Figure 4 (`fig:NemenyiMain`); the input of every other experiment. Response letter: pre-COVID window
(R1.E1), tourism data (R1.E2, R1.M7).

| Script | Run time (30 workers) | Inputs | Outputs |
|---|---|---|---|
| `01-fit-models.R` | 0.6-0.9 min per dataset and correction (about 5 min for both corrections) | `data/eurostatDataZoo.Rdata`, `data/tourismData.Rdata` | `results/01-accuracy/results-<dataset>[-hac].Rdata` |
| `02-metrics.R` | 1-2 min (single core) | the files above | `results/01-accuracy/metrics-<dataset>[-hac].Rdata`, `summary-<dataset>[-hac].txt`, `results/figures/revision-eurostat-Nemenyi-*.pdf` (not in the paper) |

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
POOL_CORRECTION=hac  Rscript experiments/01-accuracy/01-fit-models.R   # optionally: ... eurostat tourism
POOL_CORRECTION=none Rscript experiments/01-accuracy/01-fit-models.R
Rscript experiments/01-accuracy/02-metrics.R
```
