# 06 Capacity planning (Section 6)

One-step-ahead capacity = point forecast + empirical quantile of the in-sample one-step residuals of
each combination, at service levels 0.90, 0.95, 0.99, for the cross-family experiment (Eurostat,
alpha = 0.05), with both pool types (validation MSE and pAICc/qpAICc). Achieved service level, lost
sales and unsold places scaled by the in-sample mean absolute first difference, with standard errors
over series. Computed from the saved results of experiment 01 (no refit).

| Script | Inputs | Outputs |
|---|---|---|
| `capacity-planning.R` | `results/01-accuracy/results-eurostat[-ic].Rdata` | `results/tables/validation-capacity-combined.tex` (`tab:capacity-combined`), `validation-capacity-combined-se.tex` (`tab:capacity-combined-se`), `results/figures/validation-capacity-combined.pdf`; per-pool tables and figures `validation-capacity-{validation,ic}.*` (not in the paper) |

`MAIN_CORRECTION=none` (default) or `hac` selects the pools. `CAP_PNG=1` also writes a PNG of the figure.
