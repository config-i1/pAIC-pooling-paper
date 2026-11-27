# 03 Dependence corrections of the pooling test

Robustness of the pools to serial dependence of the per-observation ranks used by the Nemenyi test.

* `01-sk-correction.R`: re-runs the experiments of 01 with the "sk" long-run variance correction
  (AR(1) x seasonal AR(1) on the rank ACF, Kendall bias correction), one shared fit per series; also
  re-checks the saved plain and HAC pools (verification).
* `02-sk-compare.R`: compares the plain, HAC and sk pools at alpha = 0.05 (pool size, accuracy, Nemenyi groups).
* `03-hac-bandwidth.R`: decision study of long-run variance estimators: size of the corrected test on the
  Part A generator of the simulation (step `size`, the size table S1 of the Supplementary Material) and
  the estimators on 60 Eurostat series (step `real`).

Supports: Table 5 (`tab:robust`, HAC column; the HAC pools themselves come from experiment 01),
the corrected levels marked in Figure 5 (via experiment 04), Supplementary Table S1 (via
`experiments/07-simulation/02-supplement-tables.R`). Response letter: R1.M2, R2.9.

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `01-sk-correction.R` | about 3 min (30 workers; one fit per series, as in 01) | `data/*.Rdata`, `results/01-accuracy/results-<dataset>[-hac].Rdata` | `results/03-dependence-corrections/{results,metrics}-<dataset>-sk.Rdata`, `summary-<dataset>-sk.txt`, `sk-verification.Rdata` |
| `02-sk-compare.R` | < 1 min | results and metrics of 01 and of the sk run | `results/03-dependence-corrections/sk-compare.{txt,Rdata}` |
| `03-hac-bandwidth.R [size] [real]` | about 2 min for `size` (30 workers) | `results/07-simulation/simulation-size.Rdata` (check against the simulation, so run `experiments/07-simulation/01-simulation.R size` first), `results/01-accuracy/results-eurostat-hac.Rdata` (`real`) | `results/03-dependence-corrections/hac-bandwidth-{size,real}.Rdata` |
