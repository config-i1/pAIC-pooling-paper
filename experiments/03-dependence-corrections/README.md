# 03 Dependence corrections of the pooling test

`03-hac-bandwidth.R`: long-run variance estimators for the dependence-corrected Nemenyi test.

* `size`: size of the corrected test on the Part A generator of the simulation and on non-AR nulls
  (Supplementary Table S1, via `experiments/07-simulation/02-supplement-tables.R`).
* `real`: the estimators on 60 Eurostat series (scores recomputed from the pAICc / qpAICc fits),
  checked against the HAC pools of `results/01-accuracy/results-eurostat-ic-hac.Rdata`.

| Script | Inputs | Outputs |
|---|---|---|
| `03-hac-bandwidth.R [size] [real]` | `results/07-simulation/simulation-size.Rdata` (run `experiments/07-simulation/01-simulation.R size` first), `results/01-accuracy/results-eurostat-ic-hac.Rdata` (`real`) | `results/03-dependence-corrections/hac-bandwidth-{size,real}.Rdata` |
