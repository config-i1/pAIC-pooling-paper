# 01 Forecast accuracy (Section 5)

Fits all candidate models (15 ETS, 16 seasonal ARIMA in state-space form, 4 CES, Theta) to every
series, forms the pools with the Nemenyi/MCB test at alpha = 0.01, 0.05, 0.10, 0.25 and computes the
combinations for the ETS, ARIMA and cross-family experiments. Then computes RMSSE and SAME.

Pool input (`POOL_METHOD`):
* `validation` (default): MSE of 12-step forecasts at 25 rolling origins (13 for M3), every model
  refitted at each origin; origins are the blocks of the test. Ten methods: IC Selection, IC Weights,
  Val Selection, Val Weights, Mean, Median, Pool Mean, Pool Median, Pool IC Weights, Pool Val Weights.
* `ic`: per-observation pAICc within families, qpAICc across families; the seven methods without the
  validation ones. Output suffix `-ic`.

The test forecasts always come from the fit on the full in-sample data.

Datasets: `eurostat`, `tourism`, `m3` (main results), `eurostatPreCOVID` (robustness). Each is run with
the plain Nemenyi test (`POOL_CORRECTION=none`, no suffix); `eurostat` also with the HAC-corrected test
(`POOL_CORRECTION=hac`, suffix `-hac`, robustness).

| Script | Inputs | Outputs |
|---|---|---|
| `01-fit-models.R [dataset ...]` | `data/eurostatDataZoo.Rdata`, `data/tourismData.Rdata`, `Mcomp::M3` | `results/01-accuracy/results-<dataset>[-ic][-hac].Rdata` |
| `02-metrics.R` | every results file above | `results/01-accuracy/metrics-<dataset>[-ic][-hac].Rdata`, `summary-<dataset>[-ic][-hac].txt`, `results/figures/revision-eurostat-Nemenyi-*.pdf` (not in the paper) |

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
POOL_METHOD=validation Rscript experiments/01-accuracy/01-fit-models.R eurostat tourism m3 eurostatPreCOVID
POOL_METHOD=ic         Rscript experiments/01-accuracy/01-fit-models.R eurostat tourism m3 eurostatPreCOVID
POOL_METHOD=validation POOL_CORRECTION=hac Rscript experiments/01-accuracy/01-fit-models.R eurostat
POOL_METHOD=ic         POOL_CORRECTION=hac Rscript experiments/01-accuracy/01-fit-models.R eurostat
Rscript experiments/01-accuracy/02-metrics.R
```
