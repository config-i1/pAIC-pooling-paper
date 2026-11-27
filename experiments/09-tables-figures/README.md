# 09 Tables and figures of the paper

Writes the accuracy tables of Section 5 from the saved metrics (no refit) and the three-panel Nemenyi figure.

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `01-tables-figures.R` | < 1 min | metrics/results of 01 (and of 03 for `MAIN_CORRECTION=sk`), `results/02-theory-check/theoryCheck-*.Rdata`, `data/eurostatDataZoo.Rdata` | `results/tables/revision-main-RMSSE.tex` (Table 2), `revision-main-SAME.tex` (Table 4), `revision-robust.tex` (Table 5), `revision-tourism.tex` (response letter), `revision-theory.tex` (response letter), `revision-alpha.tex` (not in the paper), `results/figures/revision-Nemenyi-{ETS,ARIMA,Cross}.pdf` (single panels, not in the paper) |
| `02-nemenyi-figure.R` | < 1 min | `results/01-accuracy/metrics-eurostat.Rdata` | `results/figures/revision-Nemenyi.pdf` (Figure 4, `fig:NemenyiMain`), `.png` preview |

`MAIN_CORRECTION=none` (default: plain Nemenyi test), `hac` or `sk` selects the pools of the main
results; the robustness and tourism tables show the alternatives. Also prints the summaries quoted in
the text (theory summary, share of series where IC Weights is within 1% of IC Selection).
