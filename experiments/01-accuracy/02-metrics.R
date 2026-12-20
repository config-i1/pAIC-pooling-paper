#### experiments/01-accuracy/02-metrics.R -- accuracy metrics ####
# What:    For each results file of 01-fit-models.R (both
#          pool methods, all datasets), computes RMSSE and SAME per series, method, experiment and
#          alpha, and writes a plain-text summary.
# Inputs:  results/01-accuracy/results-<dataset>[-ic][-hac].Rdata (01-fit-models.R)
# Outputs: results/01-accuracy/metrics-<dataset>[-ic][-hac].Rdata
#          results/01-accuracy/summary-<dataset>[-ic][-hac].txt
#          results/figures/revision-eurostat-Nemenyi-<experiment>.pdf
# Usage:   Rscript experiments/01-accuracy/02-metrics.R   (from the repository root)
source("R/paths.R")
source("R/metrics-functions.R")

# Every results-*.Rdata present
files <- list.files(dirname(resultsPath("results-x.Rdata")), pattern="^results-.*\\.Rdata$")
for(d in sub("^results-(.*)\\.Rdata$", "\\1", files)){
        analyseDataset(d, plots=(d=="eurostat"))
}
