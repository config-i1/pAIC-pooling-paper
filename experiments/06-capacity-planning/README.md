# 06 Capacity planning (Section 6)

One-step-ahead capacity = point forecast + empirical quantile of the in-sample one-step residuals of
each combination, at service levels 0.90, 0.95, 0.99, for the seven methods of the cross-family
experiment (Eurostat, alpha = 0.05). Achieved service level, lost sales and unsold places scaled by the
in-sample mean absolute first difference. Computed from the saved results of experiment 01 (no refit).

Supports: Table 6 (`tab:capacity`), Figure 7 (`fig:CompetitionCapacity`).

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `capacity-planning.R` | < 1 min | `results/01-accuracy/results-eurostat.Rdata` | `results/tables/revision-capacity.tex`, `results/figures/revision-capacity.pdf` |

`MAIN_CORRECTION=none` (default), `hac` or `sk` selects the pools.
