# 05 Pool sizes and IC weights

For each dataset and experiment at alpha = 0.05: number of candidates, pool size, weight of the best
model, effective number of models 1/sum(w^2), IC weight outside the pool (1 - Omega) and the share of
series where it is numerically zero. The models are refitted to recover the IC weights (not stored);
the refit is skipped when `results/05-pool-statistics/pool-stats.Rdata` exists (delete it to recompute).

Supports: Table 3 (`tab:pools`). Response letter: R1.M5 (composition of the cross-family pools).

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `pool-stats.R` | < 1 min from the saved `.Rdata`; refit about 2 min (30 workers) | `data/*.Rdata`, `results/01-accuracy/results-<dataset>.Rdata` | `results/05-pool-statistics/pool-stats.{Rdata,txt}`, `results/tables/revision-pools.tex` |
