#### experiments/01-accuracy/02-metrics.R -- forecast accuracy metrics and text summaries ####
# What:    For each results file, computes RMSSE and SAME per series, method, experiment and
#          alpha, and writes a plain-text summary (accuracy quartiles, ranks, Nemenyi test on
#          RMSSE, pool sizes, alpha sensitivity, pool composition, capacity planning and
#          the long-run variance factors of the dependence correction).
#          RMSSE is scaled by sqrt(mean(diff(y)^2)) and SAME by mean(abs(diff(y))), both on the
#          in-sample data.
# Inputs:  results/01-accuracy/results-<dataset>[-hac].Rdata (from experiments/01-accuracy/01-fit-models.R)
# Outputs: results/01-accuracy/metrics-<dataset>[-hac].Rdata (RMSSE, SAME: series x methods x experiments x alphas)
#          results/01-accuracy/summary-<dataset>[-hac].txt
#          results/figures/revision-eurostat-Nemenyi-<experiment>.pdf (supplementary: uncorrected pools)
# Usage:   Rscript experiments/01-accuracy/02-metrics.R   (from the repository root)
source("R/paths.R")
source("R/metrics-functions.R")

# Datasets, including the dependence-corrected variants (suffix -hac)
for(d in c("eurostat", "eurostatPreCOVID", "tourism", "eurostat-hac", "eurostatPreCOVID-hac", "tourism-hac")){
    if(file.exists(resultsPath(paste0("results-", d, ".Rdata")))){
        analyseDataset(d, plots=(d=="eurostat"))
    }
}
