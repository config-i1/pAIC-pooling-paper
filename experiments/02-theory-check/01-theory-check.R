#### experiments/02-theory-check/01-theory-check.R -- link between the forecast-space theory and the data ####
# What:    Full combination f_F = Omega f_S + (1-Omega) f_N. Pooling (f_S) beats the full
#          combination iff
#            D = (1-Omega) M_N + 2 Omega C - (1+Omega) M_S > 0,
#          M_S, M_N = mean squared errors of the pooled / excluded combinations, C = their cross
#          moment. D is computed on the in-sample one-step errors (prediction) and compared with
#          the hold-out gain MSE_F - MSE_S (actual), for the equal-weight (Mean) and IC-weight
#          operators. The models are refitted; the pools (alpha=0.05) are taken from the
#          results of the pooling test selected by MAIN_CORRECTION (none = plain Nemenyi, default;
#          hac = HAC-corrected).
# Inputs:  data/eurostatDataZoo.Rdata, data/tourismData.Rdata,
#          results/01-accuracy/results-<dataset><suffix>.Rdata (suffix "" for none, "-hac" for hac; from experiments/01-accuracy/01-fit-models.R)
# Outputs: results/02-theory-check/theoryCheck-<dataset><suffix>.Rdata (data frame `check`, one row per series,
#          experiment and operator)
# Usage:   [MAIN_CORRECTION=none|hac] OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCORES=30 \
#            Rscript experiments/02-theory-check/01-theory-check.R   (from the repository root)
source("R/paths.R")
suppressMessages({
    source("R/pooling-functions.R")
    library(zoo)
    library(doMC)
})
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
registerDoMC(nCores())
mainCorrection <- Sys.getenv("MAIN_CORRECTION", "none")
suffixes <- c(none="", hac="-hac")
stopifnot(mainCorrection %in% names(suffixes))
suffix <- suffixes[[mainCorrection]]

seriesList <- buildDatasets()

# Moments of the pooled (S) and excluded (N) combinations for weights w (named) and pool
decomposition <- function(errors, w, pool){
    inPool <- names(w) %in% pool
    Omega <- sum(w[inPool])
    eS <- errors[, inPool, drop=FALSE] %*% (w[inPool]/Omega)
    eN <- errors[, !inPool, drop=FALSE] %*% (w[!inPool]/(1-Omega))
    MS <- mean(eS^2); MN <- mean(eN^2); C <- mean(eS*eN)
    c(Omega=Omega, r=MN/MS, rho=C/sqrt(MS*MN), D=((1-Omega)*MN + 2*Omega*C - (1+Omega)*MS)/MS)
}

theoryCheck <- function(y, h, pools){
    fitted <- fitAllModels(y, h)
    fits <- fitted$fits; family <- fitted$family
    yIn <- fitted$yInSample; yOut <- tail(as.numeric(y), h)
    errorsIn <- yIn - sapply(fits, function(x) as.numeric(fitted(x)))
    errorsOut <- yOut - sapply(fits, function(x) as.numeric(forecast(x, h=h)$mean))
    k <- sapply(fits, nparam)
    ICs <- list(ETS=sapply(fits[family=="ETS"], AICc),
                ARIMA=sapply(fits[family=="ARIMA"], AICc),
                Cross=colMeans(qpAICcMatrix(errorsIn, k)))
    out <- NULL
    for(ex in names(ICs)){
        models <- names(ICs[[ex]])
        pool <- pools[[ex]][["0.05"]]
        if(length(pool)==length(models)){
            next
        }
        weights <- list(Mean=setNames(rep(1/length(models), length(models)), models),
                        ICWeights=icWeights(ICs[[ex]]))
        for(op in names(weights)){
            w <- weights[[op]]
            # Skip when the excluded set has (numerically) no weight
            if(sum(w[!(models %in% pool)]) < 1e-8){
                next
            }
            inS <- decomposition(errorsIn[, models, drop=FALSE], w, pool)
            outS <- decomposition(errorsOut[, models, drop=FALSE], w, pool)
            out <- rbind(out, data.frame(experiment=ex, operator=op, Omega=inS["Omega"],
                                         rIn=inS["r"], rhoIn=inS["rho"], DIn=inS["D"],
                                         rOut=outS["r"], rhoOut=outS["rho"], DOut=outS["D"]))
        }
    }
    out
}

for(d in names(seriesList)){
    load(resultsPath(paste0("results-", d, suffix, ".Rdata")))
    pools <- lapply(results, "[[", "pools")
    h <- seriesList[[d]]$h
    check <- foreach(i=seq_along(seriesList[[d]]$series)) %dopar% {
        tryCatch(theoryCheck(seriesList[[d]]$series[[i]], h, pools[[i]]), error=function(e) NULL)
    }
    # Stack the per-series data frames, with the series index as the first column
    check <- do.call(rbind, Map(function(x, i) if(!is.null(x)) cbind(series=i, x), check, seq_along(check)))
    rownames(check) <- NULL
    save(check, file=resultsPath(paste0("theoryCheck-", d, suffix, ".Rdata")))
}
