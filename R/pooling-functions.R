#### R/pooling-functions.R -- pooling functions shared by all scripts ####
# What:    Candidate model pools, model fitting, quasi point AICc, the seven combination
#          methods and the full per-series pooling pipeline (poolingExperiment()).
#          Also defines the S3 methods nobs()/nparam() for tsutils::theta objects and
#          buildDatasets(), which constructs the three evaluation datasets.
# Inputs:  none (buildDatasets() reads data/eurostatDataZoo.Rdata and data/tourismData.Rdata)
# Outputs: none (functions and constants only)
# Usage:   source("R/pooling-functions.R") from the repository root; sourced by every script that
#          fits models or forms pools.
#
# One fit of all candidate models per series serves all experiments:
#   ETS      - within-family, native pAICc, AICc weights
#   ARIMA    - within-family, native pAICc, AICc weights
#   Cross    - ETS+ARIMA+CES+Theta, qpAICc on squared errors, phi = min in-sample MSE over the pool
#   CrossRel - as Cross, but on relative errors e/y (variance function V(mu)=mu^2 sensitivity check)
# Pools are formed with the Nemenyi/MCB test (greybox::rmcb) for several significance levels.
# Default correction="hac": rmcb() uses the effective sample size T/f, with f the Newey-West
# long-run variance factor of the per-observation rank series (requires greybox >= 2.0.10).
source("R/paths.R")
library(smooth)
library(greybox)
stopifnot(packageVersion("greybox") >= "2.0.10")
library(tsutils)

#### S3 methods for the Theta method of tsutils (used by nparam() and nobs()) ####
nobs.theta <- function(object, ...){
    return(length(actuals(object)))
}

nobs.thetaModel <- function(object, ...){
    return(length(actuals(object)))
}

nparam.theta <- function(object, ...){
    # -1 is because of the normalisation
    return(length(object$a)+
               length(object$b)+
               length(object$g)-!is.null(object$g))
}

nparam.thetaModel <- function(object, ...){
    return(length(object$par))
}

#### Candidate models ####
# 15 ETS models (Table 1 of the paper lists the ARIMA specifications below)
etsPool <- c("ANN", "AAN", "AAdN", "ANA", "AAA", "AAdA",
             "MNN", "MAN", "MAdN", "MNA", "MAA", "MAdA",
             "MNM", "MAM", "MAdM")

# 16 seasonal ARIMA specifications (estimated in state-space form by smooth::msarima)
arimaOrders <- list(
    list(orders=list(ar=c(0,0),i=c(1,0),ma=c(1,0)), constant=FALSE),
    list(orders=list(ar=c(0,0),i=c(2,0),ma=c(1,0)), constant=FALSE),
    list(orders=list(ar=c(0,0),i=c(2,0),ma=c(2,0)), constant=FALSE),
    list(orders=list(ar=c(1,0),i=c(1,0),ma=c(1,0)), constant=FALSE),
    list(orders=list(ar=c(1,0),i=c(1,0),ma=c(2,0)), constant=FALSE),
    list(orders=list(ar=c(0,0),i=c(1,1),ma=c(1,1)), constant=FALSE),
    list(orders=list(ar=c(0,0),i=c(2,1),ma=c(1,1)), constant=FALSE),
    list(orders=list(ar=c(0,0),i=c(2,1),ma=c(2,1)), constant=FALSE),
    list(orders=list(ar=c(1,0),i=c(1,1),ma=c(1,1)), constant=FALSE),
    list(orders=list(ar=c(1,0),i=c(1,1),ma=c(2,1)), constant=FALSE),
    list(orders=list(ar=c(0,0),i=c(0,0),ma=c(0,0)), constant=TRUE),
    list(orders=list(ar=c(1,0),i=c(0,0),ma=c(1,0)), constant=TRUE),
    list(orders=list(ar=c(0,0),i=c(1,0),ma=c(1,0)), constant=TRUE),
    list(orders=list(ar=c(0,0),i=c(0,1),ma=c(0,1)), constant=TRUE),
    list(orders=list(ar=c(1,0),i=c(0,1),ma=c(1,1)), constant=TRUE),
    list(orders=list(ar=c(0,0),i=c(1,1),ma=c(1,1)), constant=TRUE)
)
arimaNames <- sapply(arimaOrders, function(a){
    paste0("ARIMA(", a$orders$ar[1], ",", a$orders$i[1], ",", a$orders$ma[1], ")(",
           a$orders$ar[2], ",", a$orders$i[2], ",", a$orders$ma[2], ")",
           ifelse(a$constant, " with drift", ""))
})

methodsNames <- c("IC Selection", "IC Weights", "Mean", "Median",
                  "Pool Mean", "Pool Median", "Pool IC Weights")
experimentNames <- c("ETS", "ARIMA", "Cross", "CrossRel")
# Significance levels of the pooling test; 0.05 is the one used in the main results
alphas <- c(0.01, 0.05, 0.10, 0.25)

#### Model fitting ####
# Fit all candidate models (ETS, ARIMA, CES, Theta) on the in-sample part of y
# (the last h observations are the holdout); failed fits are recorded and dropped.
fitAllModels <- function(y, h){
    m <- frequency(y)
    fits <- list()
    family <- character(0)
    tryFit <- function(expr){
        tryCatch(suppressWarnings(expr), error=function(e) NULL)
    }
    for(model in etsPool){
        fits[[model]] <- tryFit(adam(y, model, lags=m, h=h, holdout=TRUE))
        family[model] <- "ETS"
    }
    for(i in seq_along(arimaOrders)){
        fits[[arimaNames[i]]] <- tryFit(msarima(y, orders=arimaOrders[[i]]$orders,
                                                constant=arimaOrders[[i]]$constant,
                                                lags=c(1,m), h=h, holdout=TRUE))
        family[arimaNames[i]] <- "ARIMA"
    }
    for(seasonality in c("none", "simple", "partial", "full")){
        name <- paste0("CES(", seasonality, ")")
        fits[[name]] <- tryFit(ces(y, seasonality=seasonality, lags=m, h=h, holdout=TRUE))
        family[name] <- "CES"
    }
    # tsutils::theta() has no holdout argument, so it is given the in-sample part only
    yInSample <- ts(head(as.numeric(y), length(y)-h), start=start(y), frequency=m)
    fits[["Theta"]] <- tryFit(tsutils::theta(yInSample))
    family["Theta"] <- "Theta"

    failed <- names(fits)[sapply(fits, is.null)]
    fits <- fits[!sapply(fits, is.null)]
    return(list(fits=fits, family=family[names(fits)], failed=failed,
                yInSample=as.numeric(yInSample)))
}

#### Information criteria ####
# AICc-type penalty
penaltyAICc <- function(k, obs){
    2 * k * obs / (obs - k - 1)
}

# Quasi point AICc: only one-step in-sample errors and the number of parameters enter.
# errors: obs x models matrix of e_t (or relative errors). phi = min MSE over the pool.
qpAICcMatrix <- function(errors, k){
    obs <- nrow(errors)
    phi <- min(colMeans(errors^2))
    # Quasi point log-likelihood: -e^2 / (2 phi); pAICc = penalty - 2 T l_t
    sweep(obs * errors^2 / phi, 2, penaltyAICc(k, obs), "+")
}

# Akaike weights
icWeights <- function(ics){
    w <- exp(-0.5*(ics - min(ics)))
    w / sum(w)
}

#### Combination ####
# Seven combination methods for a set of forecasts (h x models) or fitted values (T x models)
combineMethods <- function(values, ics, pool){
    out <- matrix(NA, nrow(values), length(methodsNames), dimnames=list(NULL, methodsNames))
    w <- icWeights(ics)
    out[,1] <- values[, which.min(ics)]
    out[,2] <- values %*% w
    out[,3] <- rowMeans(values)
    out[,4] <- apply(values, 1, median)
    out[,5] <- rowMeans(values[, pool, drop=FALSE])
    out[,6] <- apply(values[, pool, drop=FALSE], 1, median)
    out[,7] <- values[, pool, drop=FALSE] %*% icWeights(ics[pool])
    out
}

#### Full pipeline for one series ####
# Returns: mean = point forecasts (h x methods x experiments x alphas), pools, the fitted model
# names, families, failed fits, numbers of parameters, the long-run variance factor of rmcb()
# and the in-sample residuals of the combined fits at alpha=0.05 (used for capacity planning).
poolingExperiment <- function(y, h, alphas=c(0.01, 0.05, 0.10, 0.25), alphaMain=0.05,
                              correction=c("hac", "none")){
    correction <- match.arg(correction)
    fitted <- fitAllModels(y, h)
    fits <- fitted$fits
    family <- fitted$family
    yInSample <- fitted$yInSample
    obs <- length(yInSample)

    forecasts <- sapply(fits, function(x) as.numeric(forecast(x, h=h)$mean))
    fittedValues <- sapply(fits, function(x) as.numeric(fitted(x)))
    errors <- yInSample - fittedValues
    k <- sapply(fits, nparam)

    # Point scores per experiment (obs x models)
    pointScores <- list()
    pointScores$ETS <- sapply(fits[family=="ETS"], pAICc)
    pointScores$ARIMA <- sapply(fits[family=="ARIMA"], pAICc)
    pointScores$Cross <- qpAICcMatrix(errors, k)
    pointScores$CrossRel <- qpAICcMatrix(errors / yInSample, k)
    # Summary ICs: native AICc within families, mean qpAICc across families
    ICs <- list(ETS=sapply(fits[family=="ETS"], AICc),
                ARIMA=sapply(fits[family=="ARIMA"], AICc),
                Cross=colMeans(pointScores$Cross),
                CrossRel=colMeans(pointScores$CrossRel))
    modelsByExperiment <- list(ETS=names(fits)[family=="ETS"],
                               ARIMA=names(fits)[family=="ARIMA"],
                               Cross=names(fits), CrossRel=names(fits))

    pointForecasts <- array(NA, c(h, length(methodsNames), length(experimentNames), length(alphas)),
                            dimnames=list(paste0("h",1:h), methodsNames, experimentNames, alphas))
    combinedFitted <- array(NA, c(obs, length(methodsNames), length(experimentNames)),
                            dimnames=list(NULL, methodsNames, experimentNames))
    pools <- list()
    longRun <- setNames(rep(NA, length(experimentNames)), experimentNames)
    for(ex in experimentNames){
        mNames <- modelsByExperiment[[ex]]
        pools[[ex]] <- list()
        for(a in seq_along(alphas)){
            # Pool = models not significantly different from the best (Nemenyi/MCB on point scores,
            # with the T observations as blocks)
            test <- rmcb(pointScores[[ex]], level=1-alphas[a], outplot="none", correction=correction)
            pool <- rownames(test$groups)[test$groups[,1]]
            longRun[ex] <- test$factor
            pools[[ex]][[as.character(alphas[a])]] <- pool
            pointForecasts[,,ex,a] <- combineMethods(forecasts[, mNames, drop=FALSE], ICs[[ex]], pool)
            if(alphas[a]==alphaMain){
                combinedFitted[,,ex] <- combineMethods(fittedValues[, mNames, drop=FALSE], ICs[[ex]], pool)
            }
        }
    }

    return(list(mean=pointForecasts, pools=pools, models=names(fits), family=family,
                failed=fitted$failed, k=k, longRunFactor=longRun,
                combinedResiduals=yInSample - combinedFitted))
}

#### Datasets ####
# The three evaluation datasets as lists of monthly ts objects (in-sample + holdout):
#   eurostat         - 357 Eurostat series, 2012-01..2026-05, h=12
#   eurostatPreCOVID - the same series, 2012-01..2019-12 (first 96 months), h=12
#   tourism          - 305 monthly series of the tourism forecasting competition, h=24
buildDatasets <- function(){
    load(dataPath("eurostatDataZoo.Rdata"))
    load(dataPath("tourismData.Rdata"))
    datasets <- list(
        eurostat=list(h=12, series=lapply(seq_len(ncol(eurostatDataZoo)), function(i)
            ts(as.numeric(eurostatDataZoo[,i]), start=c(2012,1), frequency=12))),
        eurostatPreCOVID=list(h=12, series=lapply(seq_len(ncol(eurostatDataZoo)), function(i)
            ts(as.numeric(eurostatDataZoo[1:96,i]), start=c(2012,1), frequency=12))),
        tourism=list(h=24, series=lapply(tourismMonthly, function(s)
            ts(c(s$x, s$xx), start=start(s$x), frequency=12)))
    )
    names(datasets$eurostat$series) <- names(datasets$eurostatPreCOVID$series) <- colnames(eurostatDataZoo)
    datasets
}

# Number of parallel workers: environment variable NCORES, default detectCores()-2, capped at 30
nCores <- function(){
    n <- as.integer(Sys.getenv("NCORES", min(parallel::detectCores() - 2, 30)))
    max(1, min(n, 30))
}
