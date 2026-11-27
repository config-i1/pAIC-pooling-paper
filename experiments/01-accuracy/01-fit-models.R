#### experiments/01-accuracy/01-fit-models.R -- forecasting experiments ####
# What:    For every series of the three datasets (see buildDatasets() in R/pooling-functions.R), fits
#          all candidate models once, forms the pools and computes the seven combinations for
#          the ETS, ARIMA, cross-family (Cross) and relative-error cross-family (CrossRel)
#          experiments at alpha = 0.01, 0.05, 0.10, 0.25 (poolingExperiment()).
# Inputs:  data/eurostatDataZoo.Rdata, data/tourismData.Rdata
# Outputs: results/01-accuracy/results-<dataset>-hac.Rdata  (POOL_CORRECTION=hac, the default)
#          results/01-accuracy/results-<dataset>.Rdata      (POOL_CORRECTION=none)
#          Each file holds: results (list per series), holdout, inSample, h.
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#            POOL_CORRECTION=hac NCORES=30 Rscript experiments/01-accuracy/01-fit-models.R [dataset ...]
#          Datasets: eurostat, eurostatPreCOVID, tourism (all three if none are given).
#          The BLAS threads must be pinned in the launching shell (BLAS reads them at start-up).
#          POOL_CORRECTION: "hac" = dependence-corrected Nemenyi test (main results),
#                           "none" = plain Nemenyi test (robustness check).
source("R/paths.R")
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
suppressMessages({
    source("R/pooling-functions.R")
    library(zoo)
    library(doMC)
})
registerDoMC(nCores())

datasets <- buildDatasets()

correction <- Sys.getenv("POOL_CORRECTION", "hac")
suffix <- ifelse(correction=="none", "", paste0("-", correction))
runDatasets <- commandArgs(trailingOnly=TRUE)
if(length(runDatasets)==0){
    runDatasets <- names(datasets)
}
for(d in runDatasets){
    t0 <- Sys.time()
    h <- datasets[[d]]$h
    # One task per series; an error in a series is stored instead of stopping the run
    results <- foreach(y=datasets[[d]]$series) %dopar% {
        tryCatch(poolingExperiment(y, h=h, correction=correction),
                 error=function(e) list(error=conditionMessage(e)))
    }
    names(results) <- names(datasets[[d]]$series)
    holdout <- lapply(datasets[[d]]$series, function(y) tail(as.numeric(y), h))
    inSample <- lapply(datasets[[d]]$series, function(y) head(as.numeric(y), length(y)-h))
    save(results, holdout, inSample, h, file=resultsPath(paste0("results-", d, suffix, ".Rdata")))
    cat(d, suffix, ": ", length(results), " series, errors: ",
        sum(sapply(results, function(r) !is.null(r$error))),
        ", time: ", round(as.numeric(Sys.time()-t0, units="mins"), 1), " min\n", sep="")
}
