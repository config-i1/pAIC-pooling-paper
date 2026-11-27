#### experiments/03-dependence-corrections/01-sk-correction.R -- sensitivity run with the "sk" long-run variance correction ####
# What:    Re-runs the experiments of experiments/01-accuracy/01-fit-models.R with the pooling test corrected by the
#          "sk" factor of experiments/03-dependence-corrections/03-hac-bandwidth.R (AR(1) x seasonal AR(1), lag m = 12, on the ACF of the
#          within-row rank columns averaged over models, Kendall bias correction of the lag-1 ACF,
#          both ACFs truncated to [0, .97], f >= 1), CD = q_{alpha,p} sqrt(p(p+1) f / (12 T)).
#          greybox and R/pooling-functions.R are untouched: poolingExperiment() is reused as is, with
#          (i) rmcb() replaced in its enclosing environment by rmcbSk(), which forms the pool
#          exactly as greybox::rmcb() (same ranks, same mean ranks taken from rmcb(correction=
#          "none"), same "interval overlaps the best" rule as groups[,1]) but with a given factor
#          f, and (ii) fitAllModels() replaced by a cached fit, so that all corrections share one fit
#          per series.
#          Corrections computed per series: "sk" (new), "hacR" (re-implementation with the greybox
#          HAC factor), "hac" and "none" (greybox::rmcb). hacR/hac/none are compared with the saved
#          results/01-accuracy/results-<dataset>[-hac].Rdata (verification); only "sk" is saved.
# Inputs:  data/*.Rdata, results/01-accuracy/results-<dataset>[-hac].Rdata (for the verification)
# Outputs: results/03-dependence-corrections/{results,metrics}-<dataset>-sk.Rdata,
#          results/03-dependence-corrections/summary-<dataset>-sk.txt (via analyseDataset() of experiments/01-accuracy/02-metrics.R),
#          results/03-dependence-corrections/sk-verification.Rdata
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCORES=30 \
#            Rscript experiments/03-dependence-corrections/01-sk-correction.R [dataset ...]
#          SK_CHECK_N=<n>: only the first n series of each dataset, nothing saved (quick check).
source("R/paths.R")
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
suppressMessages({
    source("R/pooling-functions.R")
    library(zoo)
    library(doMC)
})
registerDoMC(nCores())

#### sk factor (as fSk() in experiments/03-dependence-corrections/03-hac-bandwidth.R) ####
columnACF <- function(R, lagMax){
    X <- sweep(R, 2, colMeans(R))
    gamma0 <- colSums(X^2)
    X <- X[, gamma0 > 1e-12, drop=FALSE]
    gamma0 <- gamma0[gamma0 > 1e-12]
    obs <- nrow(X)
    acfs <- sapply(1:lagMax, function(j){
        colSums(X[(j+1):obs,, drop=FALSE] * X[1:(obs-j),, drop=FALSE])
    })
    acfs <- matrix(acfs, ncol(X), lagMax)
    sweep(acfs, 1, gamma0, "/")
}
skFactor <- function(R, m=12){
    r <- colMeans(columnACF(R, m))
    r[1] <- r[1] + (1+3*r[1])/nrow(R)
    phi <- min(max(r[1], 0), 0.97)
    Phi <- min(max(r[m], 0), 0.97)
    max(1, (1+phi)/(1-phi) * (1+Phi)/(1-Phi))
}

#### Pool-forming step ####
# Same interface as the call in poolingExperiment(); returns groups (first column = pool) and factor
rmcbSk <- function(data, level=0.95, outplot="none", correction="none"){
    if(correction %in% c("none", "hac")){
        return(greybox::rmcb(data, level=level, outplot="none", correction=correction))
    }
    base <- greybox::rmcb(data, level=level, outplot="none", correction="none")
    R <- t(apply(data, 1, rank, na.last=TRUE, ties.method="average"))
    f <- switch(correction, hacR=greybox:::rmcbLongRunFactor(R), sk=skFactor(R),
                stop("unknown correction"))
    p <- ncol(data)
    obs <- nrow(data)
    # As rmcb(): half-width qStat, intervals mean -/+ qStat on the sorted mean ranks
    qStat <- qtukey(level, p, Inf) * sqrt((p*(p+1))/(12*obs/f))/2
    means <- base$mean
    lower <- means - qStat
    upper <- means + qStat
    hit <- which(!(upper < lower[1] | lower > upper[1]))
    inPool <- rep(FALSE, p)
    inPool[min(hit):max(hit)] <- TRUE
    list(groups=matrix(inPool, ncol=1, dimnames=list(names(means), "Group1")), factor=f, mean=means)
}

corrections <- c("sk", "hacR", "hac", "none")
runSeries <- function(y, h){
    fitted <- fitAllModels(y, h)
    env <- new.env(parent=globalenv())
    env$fitAllModels <- function(y, h) fitted
    env$rmcb <- rmcbSk
    pe <- poolingExperiment
    environment(pe) <- env
    formals(pe)$correction <- corrections
    sapply(corrections, function(cr) pe(y, h=h, correction=cr), simplify=FALSE)
}

#### Run ####
datasets <- buildDatasets()
runDatasets <- commandArgs(trailingOnly=TRUE)
if(length(runDatasets)==0){
    runDatasets <- names(datasets)
}
checkN <- as.integer(Sys.getenv("SK_CHECK_N", 0))
verification <- list()
if(file.exists(resultsPath("sk-verification.Rdata")) && checkN==0){
    load(resultsPath("sk-verification.Rdata"))
}
for(d in runDatasets){
    t0 <- Sys.time()
    h <- datasets[[d]]$h
    series <- datasets[[d]]$series
    if(checkN > 0){
        series <- series[seq_len(checkN)]
    }
    all <- foreach(y=series) %dopar% {
        tryCatch(runSeries(y, h=h), error=function(e) list(error=conditionMessage(e)))
    }
    names(all) <- names(series)

    # Verification against the saved results
    saved <- list()
    load(resultsPath(paste0("results-", d, "-hac.Rdata")), envir=e1 <- new.env())
    load(resultsPath(paste0("results-", d, ".Rdata")), envir=e0 <- new.env())
    cmp <- function(new, ref){
        c(pools=identical(new$pools, ref$pools), mean=identical(new$mean, ref$mean),
          factor=isTRUE(all.equal(new$longRunFactor, ref$longRunFactor)))
    }
    check <- t(sapply(seq_along(all), function(i){
        if(!is.null(all[[i]]$error)) return(rep(NA, 9))
        c(hacR=cmp(all[[i]]$hacR, e1$results[[i]]), hac=cmp(all[[i]]$hac, e1$results[[i]]),
          none=cmp(all[[i]]$none, e0$results[[i]]))
    }))
    cat(d, ": all TRUE share by check\n")
    print(round(colMeans(check), 4))
    if(checkN > 0) next
    verification[[d]] <- check

    results <- lapply(all, function(r) if(!is.null(r$error)) r else r$sk)
    holdout <- lapply(datasets[[d]]$series, function(y) tail(as.numeric(y), h))
    inSample <- lapply(datasets[[d]]$series, function(y) head(as.numeric(y), length(y)-h))
    save(results, holdout, inSample, h, file=resultsPath(paste0("results-", d, "-sk.Rdata")))
    cat(d, "-sk: ", length(results), " series, errors: ",
        sum(sapply(results, function(r) !is.null(r$error))),
        ", time: ", round(as.numeric(Sys.time()-t0, units="mins"), 1), " min\n", sep="")
    rm(all)
}
if(checkN==0){
    save(verification, file=resultsPath("sk-verification.Rdata"))
    # Metrics and summaries in the format of experiments/01-accuracy/02-metrics.R
    source("R/metrics-functions.R")
    for(d in runDatasets){
        analyseDataset(paste0(d, "-sk"))
    }
}
