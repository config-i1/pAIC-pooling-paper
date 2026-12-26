# 09 Tables and figures

Writes the accuracy tables and the supplementary tables from the saved metrics (no refit), and the
figures of the sensitivity of the pools to the level of the Nemenyi test.

| Script | Inputs | Outputs |
|---|---|---|
| `01-tables-figures.R` | `results/01-accuracy/metrics-<d>[-ic].Rdata` | `results/tables/validation-combined-{eurostat,tourism,m3,all}.{tex,pdf}` (RMSSE and SAME: mean, median, mean ranks with Nemenyi top groups), `validation-combined-{eurostatPreCOVID,eurostat-hac}.*` (robustness, RMSSE) |
| `02-pool-sensitivity.R [dataset]` | `results/01-accuracy/results-<d>.Rdata`, data | `results/09-tables-figures/pool-sensitivity-<d>.Rdata` (cache), `results/figures/validation-sens-<d>-{ic,validation}.pdf` |
| `03-relative-tables.R` | `results/01-accuracy/metrics-<d>[-ic].Rdata` | `results/tables/validation-relative-{eurostat,tourism,m3,all}.{tex,pdf}` (Supplementary Material: relative RMSSE and % wins against IC Selection, Val Selection and Mean) |

`02-pool-sensitivity.R` refits the final models in parallel (`NCORES`) and caches the result; delete the
cache or set `SENS_REFIT=1` to recompute. `SENS_PNG=1` also writes PNG previews.
