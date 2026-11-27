# 08 Statistics for the response letter

`variability.R`: dispersion and tail risk of RMSSE across series (standard deviation, IQR, upper
quantiles, maximum, regret relative to the best method per series, ratio to IC Weights) for the
pooled and unpooled combinations and the IC-based methods at alpha = 0.05. Prepared for the response
to the reviewers; not in the paper. Console output only.

| Script | Run time | Inputs | Outputs |
|---|---|---|---|
| `variability.R` | < 1 min | `results/01-accuracy/metrics-{eurostat,eurostatPreCOVID,tourism}.Rdata` | console |

Other analyses reported only in the response letter live with their experiment: the theory check
(`experiments/02-theory-check`), the alpha* matching (`experiments/04-significance-level/01-alpha-path.R`),
the tourism table (`results/tables/revision-tourism.tex`).
