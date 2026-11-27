# 04 Significance level of the pooling test (Section 5.6)

A correction with long-run variance factor f is the plain test at a series-specific level alpha'.
`01-alpha-path.R` runs the plain test on a log grid of alpha (0.25 to 1e-40; one fit per series,
checked identical to the saved results of 01 at 0.01/0.05/0.10/0.25), computes the implied alpha' of
the HAC and sk corrections, the fixed alpha* with the same mean pool size and the accuracy/Jaccard
comparison. `02-alpha-path-logit.R` extends the path on the logit scale from 1e-160 (all models pooled)
to 1 - 1e-160 (selection) and draws Figures 5 and 6. `03-full-pool-alpha.R` finds, per series, the
level below which every candidate is pooled.

Supports: Figure 5 (`fig:alphaPath`), Figure 6 (`fig:alphaPathFull`). Response letter: R1.M2 (3)
(alpha* matching, Jaccard 0.89-0.98), R1.m(ii). `03-full-pool-alpha.R` and the pre-COVID/tourism
alpha paths are not in the paper.

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `01-alpha-path.R` | about 3 min (30 workers); `ALPHA_REFIT=0`: under 1 min from the saved grids | `data/*.Rdata`, results/metrics of 01 and 03 (`-hac`, `-sk`) | `results/04-significance-level/alpha-grid-<dataset>.Rdata`, `alpha-equivalence.{Rdata,txt}`, `results/figures/revision-alpha-path-{eurostatPreCOVID,tourism}.pdf` |
| `02-alpha-path-logit.R` | 1-5 min (single core); `ALPHA_LOGIT_REFIT=0`: seconds (plots from the saved `alpha-path-logit.Rdata`) | `alpha-grid-eurostat.Rdata`, `alpha-equivalence.Rdata` | `results/04-significance-level/alpha-path-logit.Rdata`, `results/figures/revision-alpha-path.pdf`, `revision-alpha-path-extended.pdf` |
| `03-full-pool-alpha.R` | < 1 min | `alpha-grid-eurostat.Rdata` | `results/04-significance-level/full-pool-alpha.txt`, `results/figures/full-pool-alpha.{pdf,png}` |
