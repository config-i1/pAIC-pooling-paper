#### experiments/01-accuracy/01-fit-models.R -- model fitting, pools and combinations ####
# What:    For every series, re-estimates all
#          candidate models at each rolling validation origin, forms the pools from the per-origin
#          validation MSE and computes the ten combinations (R/pooling-functions.R) for the
#          ETS, ARIMA and cross-family experiments at alpha = 0.01, 0.05, 0.10, 0.25.
# Inputs:  data/eurostatDataZoo.Rdata (data/tourismData.Rdata and Mcomp::M3 (read by buildDatasets())
# Outputs: results/01-accuracy/results-<dataset>[-ic][-hac].Rdata
#          Each file holds: results (list per series), holdout, inSample, h, valOrigins, valHorizon.
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#            NCORES=30 VAL_ORIGINS=25 Rscript experiments/01-accuracy/01-fit-models.R [dataset ...]
#          Datasets: eurostat (default), eurostatPreCOVID, tourism, m3. POOL_CORRECTION: "none"
#          (default, plain Nemenyi test as in Table 2) or "hac". POOL_METHOD: "validation" (default)
#          or "ic" (pAICc / qpAICc pools as in the paper; output suffix -ic, no validation fits).
#          The validation design is set per dataset in buildDatasets(); VAL_ORIGINS / VAL_HORIZON
#          override it.
#          Run time: 26 fits per model and series (25 origins + final fit); about 6.5 min for
#          eurostat with 30 workers (POOL_METHOD=ic: under 1 min).
#          Parallel backend: doMC (fork-based) works on Linux/macOS only. On Windows the script
#          switches to a doParallel socket cluster.
source("R/paths.R")
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
suppressMessages({
    source("R/pooling-functions.R")
    library(zoo)
    library(foreach)
})
if(.Platform$OS.type=="windows"){
    suppressMessages(library(doParallel))
    cl <- parallel::makeCluster(nCores())
    registerDoParallel(cl)
    # Socket workers start empty: move them to the repository root and load the functions there
    invisible(parallel::clusterCall(cl, setwd, getwd()))
    invisible(parallel::clusterEvalQ(cl, suppressMessages(
        source("R/pooling-functions.R"))))
} else {
    suppressMessages(library(doMC))
    registerDoMC(nCores())
}

datasets <- buildDatasets()

correction <- Sys.getenv("POOL_CORRECTION", "none")
suffix <- paste0(ifelse(poolMethod=="ic", "-ic", ""), ifelse(correction=="none", "", paste0("-", correction)))
runDatasets <- commandArgs(trailingOnly=TRUE)
if(length(runDatasets)==0){
    # Default: eurostat (Table 2); name eurostatPreCOVID, tourism or m3 on the command line.
    runDatasets <- "eurostat"  # names(datasets)
}
for(d in runDatasets){
    t0 <- Sys.time()
    h <- datasets[[d]]$h
    nOrig <- datasets[[d]]$valOrigins
    hVal <- datasets[[d]]$valHorizon
    # One task per series; an error in a series is stored instead of stopping the run
    results <- foreach(y=datasets[[d]]$series) %dopar% {
        tryCatch(poolingExperiment(y, h=h, correction=correction,
                                   nOrigins=nOrig, hVal=hVal, method=poolMethod),
                 error=function(e) list(error=conditionMessage(e)))
    }
    names(results) <- names(datasets[[d]]$series)
    holdout <- lapply(datasets[[d]]$series, function(y) tail(as.numeric(y), h))
    inSample <- lapply(datasets[[d]]$series, function(y) head(as.numeric(y), length(y)-h))
    valOrigins <- nOrig; valHorizon <- hVal
    save(results, holdout, inSample, h, valOrigins, valHorizon, poolMethod,
         file=resultsPath(paste0("results-", d, suffix, ".Rdata")))
    cat(d, suffix, ": ", length(results), " series, pools: ", poolMethod,
        ifelse(poolMethod=="validation", paste0(", ", nOrig, " origins x ", hVal, " steps"), ""), ", errors: ",
        sum(sapply(results, function(r) !is.null(r$error))),
        ", time: ", round(as.numeric(Sys.time()-t0, units="mins"), 1), " min\n", sep="")
}
if(.Platform$OS.type=="windows") parallel::stopCluster(cl)

