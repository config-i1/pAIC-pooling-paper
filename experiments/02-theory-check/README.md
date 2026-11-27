# 02 Theory check (response letter only)

Checks the forecast-space condition for pooling to beat the full combination,
D = (1-Omega) M_N + 2 Omega C - (1+Omega) M_S > 0, computed on the in-sample one-step errors, against
the hold-out outcome, for the equal-weight and IC-weight operators (models refitted; pools from
experiment 01). `02-theory-check-baserate.R` scores it as a classifier of the hold-out sign against the
base rate (kappa, AUC, Spearman, calibration, split-half threshold).

No longer in the paper. Reported in the response to the reviewers (R1.M1); `results/tables/revision-theory.tex`
(written by `experiments/09-tables-figures/01-tables-figures.R`) summarises it.

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `01-theory-check.R` | about 2 min (30 workers) | `data/*.Rdata`, `results/01-accuracy/results-<dataset>[-hac].Rdata` | `results/02-theory-check/theoryCheck-<dataset>[-hac].Rdata` |
| `02-theory-check-baserate.R` | < 1 min | the files above | `results/02-theory-check/theoryCheckBaserate.Rdata`, `theory-check-baserate.txt` |

`MAIN_CORRECTION=none` (default) or `hac` selects the pools. The saved `-hac` files come from a run with
`MAIN_CORRECTION=hac`.
