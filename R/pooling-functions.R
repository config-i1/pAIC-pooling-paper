#### R/pooling-functions.R -- pooling functions shared by all scripts ####
# What:    Candidate models, model fitting, rolling-origin validation errors, information criteria,
#          the pooling test, the ten combination methods and the full per-series pipeline
#          (poolingExperiment()). Also defines the S3 methods nobs()/nparam() for tsutils::theta
#          objects and buildDatasets(), which constructs the evaluation datasets.
#          Pools are formed from rolling-origin validation errors or from pAICc / qpAICc.
#          Validation design: the last nOrigins + hVal - 1 months of the in-sample data (36 with the
#          defaults nOrigins = 25 and hVal = 12). At each of the nOrigins origins every candidate model is
#          re-estimated on all the data up to the origin and forecasts hVal steps ahead, so each origin
#          has a full hVal-step forecast inside the validation window. The score of a model at an
#          origin is the MSE over the hVal horizons. The origins x models matrix of these MSEs is the
#          input of the Nemenyi/MCB test (origins = blocks).
#          The holdout forecasts come from a fit on the full in-sample data.
#          POOL_METHOD selects how the pools are formed (one set of scripts for both approaches):
#            "validation" (default): per-origin validation MSE; ten methods incl. Val Selection/Weights
#            "ic": pAICc within families and qpAICc across families, as in the paper; the seven
#                  methods of the paper; no validation fits (output files get the suffix -ic)
#          Validation design per dataset (buildDatasets(), overridable with VAL_ORIGINS / VAL_HORIZON):
#            eurostat, eurostatPreCOVID: 36-month window, horizon 12 -> 25 origins
#            tourism:                    36-month window, horizon 12 -> 25 origins (test set 12)
#            m3:                         24-month window, horizon 12 -> 13 origins
# Inputs:  none (buildDatasets() reads data/eurostatDataZoo.Rdata, data/tourismData.Rdata and Mcomp::M3)
# Outputs: none (functions and constants only)
# Usage:   source("R/pooling-functions.R") from the
#          repository root. Number of origins: environment variable VAL_ORIGINS or the nOrigins
#          argument of poolingExperiment(); validation horizon: VAL_HORIZON or hVal. If unset, the
#          dataset defaults of buildDatasets() are used.
#
# Experiments (one fit per series and origin serves all of them):
#   ETS    - ETS candidates; pool from validation MSE; IC methods use native AICc
#   ARIMA  - ARIMA candidates; pool from validation MSE; IC methods use native AICc
#   Cross  - ETS+ARIMA+CES+Theta; pool from validation MSE; IC methods use mean qpAICc
source("R/paths.R")
library(smooth)
library(greybox)
stopifnot(packageVersion("greybox") >= "2.0.10")
library(tsutils)

#### Validation settings ####
# Global defaults; each dataset in buildDatasets() carries its own valOrigins / valHorizon, and the
# environment variables VAL_ORIGINS / VAL_HORIZON, if set, override both.
valOrigins <- as.integer(Sys.getenv("VAL_ORIGINS", 25))   # number of rolling origins (editable)
valHorizon <- as.integer(Sys.getenv("VAL_HORIZON", 12))   # forecast horizon at each origin
# Pool method: "validation" (rolling-origin validation MSE) or "ic" (pAICc / qpAICc, as in the paper)
poolMethod <- Sys.getenv("POOL_METHOD", "validation")
stopifnot(poolMethod %in% c("validation", "ic"))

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

methodsNames <- c("IC Selection", "IC Weights", "Val Selection", "Val Weights",
                  "Mean", "Median", "Pool Mean", "Pool Median", "Pool IC Weights", "Pool Val Weights")
# With POOL_METHOD=ic there are no validation errors: the seven methods of the paper
if(poolMethod=="ic"){
    methodsNames <- setdiff(methodsNames, c("Val Selection", "Val Weights", "Pool Val Weights"))
}
experimentNames <- c("ETS", "ARIMA", "Cross")
# Significance levels of the pooling test; 0.05 is the one used in the main results
alphas <- c(0.01, 0.05, 0.10, 0.25)

#### Model fitting ####
# Fit all candidate models (ETS, ARIMA, CES, Theta) on the whole of y (no holdout inside the fit);
# failed fits are recorded and dropped. Used both at each validation origin and for the final fit.
fitAllModels <- function(y){
    m <- frequency(y)
    fits <- list()
    family <- character(0)
    tryFit <- function(expr){
        tryCatch(suppressWarnings(expr), error=function(e) NULL)
    }
    for(model in etsPool){
        fits[[model]] <- tryFit(adam(y, model, lags=m, holdout=FALSE))
        family[model] <- "ETS"
    }
    for(i in seq_along(arimaOrders)){
        fits[[arimaNames[i]]] <- tryFit(msarima(y, orders=arimaOrders[[i]]$orders,
                                                constant=arimaOrders[[i]]$constant,
                                                lags=c(1,m), holdout=FALSE))
        family[arimaNames[i]] <- "ARIMA"
    }
    for(seasonality in c("none", "simple", "partial", "full")){
        name <- paste0("CES(", seasonality, ")")
        fits[[name]] <- tryFit(ces(y, seasonality=seasonality, lags=m, holdout=FALSE))
        family[name] <- "CES"
    }
    fits[["Theta"]] <- tryFit(tsutils::theta(y))
    family["Theta"] <- "Theta"

    failed <- names(fits)[sapply(fits, is.null)]
    fits <- fits[!sapply(fits, is.null)]
    return(list(fits=fits, family=family, failed=failed))
}

# Point forecasts (h x models) of a list of fits; a model whose forecast fails gets NA
forecastAll <- function(fits, h){
    sapply(fits, function(x){
        f <- tryCatch(as.numeric(forecast(x, h=h)$mean), error=function(e) rep(NA_real_, h))
        if(length(f)!=h) f <- rep(NA_real_, h)
        f
    })
}

#### Rolling-origin validation ####
# yIn: in-sample series (ts). Origins are the last nOrigins positions that leave hVal observations
# after them: o = T-hVal-nOrigins+1, ..., T-hVal. At each origin all models are re-estimated on
# yIn[1:o] and forecast hVal steps.
# Returns valMSE: nOrigins x models matrix (MSE over the hVal horizons), with NA where a model failed,
# and the origins used.
validationErrors <- function(yIn, nOrigins=valOrigins, hVal=valHorizon){
    obs <- length(yIn)
    origins <- (obs - hVal - nOrigins + 1):(obs - hVal)
    # Relaxed from 2*frequency: one tourism series has 19 months before its first origin; models
    # that cannot be estimated there are dropped for that series
    if(origins[1] < frequency(yIn) + 2){
        stop("Too few observations before the first validation origin (", origins[1], ")")
    }
    allModels <- c(etsPool, arimaNames, paste0("CES(", c("none", "simple", "partial", "full"), ")"), "Theta")
    valMSE <- matrix(NA_real_, nOrigins, length(allModels),
                     dimnames=list(paste0("o", origins), allModels))
    for(j in seq_along(origins)){
        o <- origins[j]
        ySub <- ts(head(as.numeric(yIn), o), start=start(yIn), frequency=frequency(yIn))
        actual <- as.numeric(yIn)[o + 1:hVal]
        fitted <- fitAllModels(ySub)
        if(length(fitted$fits)==0) next
        fc <- forecastAll(fitted$fits, hVal)
        valMSE[j, colnames(fc)] <- colMeans((actual - fc)^2)
    }
    list(valMSE=valMSE, origins=origins)
}

#### Information criteria ####
# AICc-type penalty
penaltyAICc <- function(k, obs){
    2 * k * obs / (obs - k - 1)
}

# Quasi point AICc: only one-step in-sample errors and the number of parameters enter.
# errors: obs x models matrix of e_t (or relative errors). phi = min MSE over the pool.
# Used here only for the IC Selection / IC Weights benchmarks of the Cross experiment.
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

# Inverse-MSE weights (Bates-Granger) from the mean validation MSE of each model
valWeights <- function(mse){
    w <- 1 / mse
    w / sum(w)
}

#### Combination ####
# Ten combination methods for a set of forecasts (h x models) or fitted values (T x models).
# ics: summary IC per model; mse: mean validation MSE per model; pool: names of pooled models.
combineMethods <- function(values, ics, mse, pool){
    out <- matrix(NA, nrow(values), length(methodsNames), dimnames=list(NULL, methodsNames))
    out[, "IC Selection"] <- values[, which.min(ics)]
    out[, "IC Weights"] <- values %*% icWeights(ics)
    if(!is.null(mse)){   # validation methods only with POOL_METHOD=validation
    out[, "Val Selection"] <- values[, which.min(mse)]
    out[, "Val Weights"] <- values %*% valWeights(mse)
    out[, "Pool Val Weights"] <- values[, pool, drop=FALSE] %*% valWeights(mse[pool])
    }
    out[, "Mean"] <- rowMeans(values)
    out[, "Median"] <- apply(values, 1, median)
    out[, "Pool Mean"] <- rowMeans(values[, pool, drop=FALSE])
    out[, "Pool Median"] <- apply(values[, pool, drop=FALSE], 1, median)
    out[, "Pool IC Weights"] <- values[, pool, drop=FALSE] %*% icWeights(ics[pool])
    out
}

#### Full pipeline for one series ####
# Returns: mean = point forecasts (h x methods x experiments x alphas), pools, the candidate model
# names, families, failed models, numbers of parameters, the long-run variance factor of rmcb(),
# the validation MSE matrix and the validation origins.
poolingExperiment <- function(y, h, alphas=c(0.01, 0.05, 0.10, 0.25), alphaMain=0.05,
                              correction=c("none", "hac"), nOrigins=valOrigins, hVal=valHorizon,
                              method=poolMethod){
    correction <- match.arg(correction)
    m <- frequency(y)
    yIn <- ts(head(as.numeric(y), length(y)-h), start=start(y), frequency=m)
    obs <- length(yIn)

    # Validation: re-estimate all models at every origin (skipped with method="ic")
    useVal <- method=="validation"
    if(useVal){
        val <- validationErrors(yIn, nOrigins, hVal)
    }

    # Final fit on the whole in-sample data, for the holdout forecasts and the IC benchmarks
    fitted <- fitAllModels(yIn)
    fits <- fitted$fits
    forecasts <- forecastAll(fits, h)
    # Candidates: models that fitted and forecast at the final fit and at every validation origin
    ok <- colnames(forecasts)[colSums(is.na(forecasts))==0]
    if(useVal) ok <- intersect(ok, colnames(val$valMSE)[colSums(is.na(val$valMSE))==0])
    failed <- setdiff(names(fitted$family), ok)
    fits <- fits[ok]
    forecasts <- forecasts[, ok, drop=FALSE]
    family <- fitted$family[ok]
    valMSE <- if(useVal) val$valMSE[, ok, drop=FALSE] else NULL
    meanValMSE <- if(useVal) colMeans(valMSE) else NULL

    fittedValues <- sapply(fits, function(x) as.numeric(fitted(x)))
    errors <- as.numeric(yIn) - fittedValues
    k <- sapply(fits, nparam)

    # Point scores of the paper (obs x models), the pooling input with method="ic"
    pointScores <- list(ETS=sapply(fits[family=="ETS"], pAICc),
                        ARIMA=sapply(fits[family=="ARIMA"], pAICc),
                        Cross=qpAICcMatrix(errors, k))
    # Summary ICs for the IC benchmarks: native AICc within families, mean qpAICc across families
    ICs <- list(ETS=sapply(fits[family=="ETS"], AICc),
                ARIMA=sapply(fits[family=="ARIMA"], AICc),
                Cross=colMeans(pointScores$Cross))
    modelsByExperiment <- list(ETS=names(fits)[family=="ETS"],
                               ARIMA=names(fits)[family=="ARIMA"],
                               Cross=names(fits))

    pointForecasts <- array(NA, c(h, length(methodsNames), length(experimentNames), length(alphas)),
                            dimnames=list(paste0("h",1:h), methodsNames, experimentNames, alphas))
    # Combined in-sample fitted values at alphaMain, for capacity planning (Section 6, experiments/06-capacity-planning)
    combinedFitted <- array(NA, c(obs, length(methodsNames), length(experimentNames)),
                            dimnames=list(NULL, methodsNames, experimentNames))
    pools <- list()
    longRun <- setNames(rep(NA, length(experimentNames)), experimentNames)
    for(ex in experimentNames){
        mNames <- modelsByExperiment[[ex]]
        pools[[ex]] <- list()
        for(a in seq_along(alphas)){
            # Pool = models not significantly different from the best (Nemenyi/MCB on the
            # per-origin validation MSE, with the origins as blocks; or, with method="ic", on the
            # per-observation pAICc / qpAICc, with the observations as blocks)
            if(length(mNames) > 1){
                scores <- if(useVal) valMSE[, mNames, drop=FALSE] else pointScores[[ex]][, mNames, drop=FALSE]
                test <- rmcb(scores, level=1-alphas[a], outplot="none",
                             correction=correction)
                pool <- rownames(test$groups)[test$groups[,1]]
                if(!is.null(test$factor)) longRun[ex] <- test$factor
            } else {
                pool <- mNames
            }
            pools[[ex]][[as.character(alphas[a])]] <- pool
            pointForecasts[,,ex,a] <- combineMethods(forecasts[, mNames, drop=FALSE], ICs[[ex]][mNames],
                                                     meanValMSE[mNames], pool)
            if(alphas[a]==alphaMain){
                combinedFitted[,,ex] <- combineMethods(fittedValues[, mNames, drop=FALSE], ICs[[ex]][mNames],
                                                       meanValMSE[mNames], pool)
            }
        }
    }

    return(list(mean=pointForecasts, pools=pools, models=names(fits), family=family,
                failed=failed, k=k, longRunFactor=longRun,
                valMSE=valMSE, valOrigins=if(useVal) val$origins else NULL, poolMethod=method,
                combinedResiduals=as.numeric(yIn) - combinedFitted))  # capacity planning (Section 6)
}

#### Datasets ####
# The three evaluation datasets as lists of monthly ts objects (in-sample + holdout):
#   eurostat         - 357 Eurostat series, 2012-01..2026-05, h=12
#   eurostatPreCOVID - the same series, 2012-01..2019-12 (first 96 months), h=12
#   tourism          - 305 monthly series of the tourism forecasting competition, h=24
#                      (h=12 here, see below)
#   m3               - 1428 monthly series of the M3 competition (Mcomp), training and test joined
#                      into complete series, the last 12 months as test set, h=12
# Each dataset also carries its validation design (valOrigins, valHorizon): validation window of
# valOrigins + valHorizon - 1 months before the test set.
buildDatasets <- function(){
    load(dataPath("eurostatDataZoo.Rdata"))
    load(dataPath("tourismData.Rdata"))
    m3Monthly <- subset(Mcomp::M3, "monthly")
    datasets <- list(
        eurostat=list(h=12, valOrigins=25, valHorizon=12, series=lapply(seq_len(ncol(eurostatDataZoo)), function(i)
            ts(as.numeric(eurostatDataZoo[,i]), start=c(2012,1), frequency=12))),
        eurostatPreCOVID=list(h=12, valOrigins=25, valHorizon=12, series=lapply(seq_len(ncol(eurostatDataZoo)), function(i)
            ts(as.numeric(eurostatDataZoo[1:96,i]), start=c(2012,1), frequency=12))),
        # Same design as eurostat: training and test joined, last 12 months as test set, 36-month
        # validation window, 25 origins of 12-step forecasts
        tourism=list(h=12, valOrigins=25, valHorizon=12, series=lapply(tourismMonthly, function(s)
            ts(c(s$x, s$xx), start=start(s$x), frequency=12))),
        # 24-month validation window, 12-step forecasts: 13 origins
        m3=list(h=12, valOrigins=13, valHorizon=12, series=lapply(m3Monthly, function(s)
            ts(c(s$x, s$xx), start=start(s$x), frequency=12)))
    )
    names(datasets$eurostat$series) <- names(datasets$eurostatPreCOVID$series) <- colnames(eurostatDataZoo)
    names(datasets$m3$series) <- names(m3Monthly)
    # Validation design: environment variables override the dataset defaults
    for(d in names(datasets)){
        if(nzchar(Sys.getenv("VAL_ORIGINS"))) datasets[[d]]$valOrigins <- valOrigins
        if(nzchar(Sys.getenv("VAL_HORIZON"))) datasets[[d]]$valHorizon <- valHorizon
    }
    datasets
}

# Number of parallel workers: environment variable NCORES, default detectCores()-1 (all cores but one)
nCores <- function(){
    n <- as.integer(Sys.getenv("NCORES", parallel::detectCores() - 1))
    max(1, n)
}

