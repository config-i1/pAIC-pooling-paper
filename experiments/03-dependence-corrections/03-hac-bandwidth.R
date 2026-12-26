#### experiments/03-dependence-corrections/03-hac-bandwidth.R -- long-run variance estimators for the HAC-corrected pooling test ####
# What:    Decision study (prototype, greybox untouched) of the long-run variance factor f used by
#          greybox::rmcb(correction="hac"), CD = q_{alpha,p} sqrt(p(p+1) f / (12 T)).
#          Every candidate takes the T x p score matrix, ranks it within rows exactly as rmcb()
#          does (rank, ties "average") and returns f >= 1. Candidates:
#            a   Bartlett, fixed L = floor(4 (T/100)^(2/9)), mean of per-model factors (= rmcb now)
#            b   Bartlett, Andrews (1991) AR(1) plug-in bandwidth (pooled over models), mean of factors
#            c   Andrews-Monahan (1992): AR(1) prewhitening per model, Bartlett/Andrews on the
#                residuals, recoloured with 1/(1-rho)^2, mean of factors
#            d   parametric AR(1): (1+rho)/(1-rho), rho = mean of the per-model lag-1 ACFs, rho <= .97
#            dm  as d, but the mean of the per-model factors (mean-of-factors as rmcb)
#            dk  as d with Kendall bias correction rho + (1+3 rho)/T
#            e   Quadratic Spectral kernel, Andrews AR(1) plug-in bandwidth, mean of factors
#            g   AR(k) sieve (Yule-Walker) on the ACF averaged over models, k by AIC (n = T), k <= 12
#            g2  as g with AIC n = T (p-1)
#            s   parametric AR(1) x seasonal AR(1) (lag m = 12) on the pooled ACF
#            sk  as s with the Kendall bias correction of the lag-1 ACF
#          Rejection ("pool < p") is computed without rmcb(): it happens iff the range of the
#          mean ranks exceeds CD(f), i.e. iff f < fStar = 12 T range^2 / (q^2 p (p+1)).
# Steps:   size  - Part A grid of experiments/07-simulation/01-simulation.R (same generator and seeds) + non-AR nulls
#          real  - 60 random Eurostat series: scores recomputed with fitAllModels(), f and pools
# Outputs: results/03-dependence-corrections/hac-bandwidth-size.Rdata, results/03-dependence-corrections/hac-bandwidth-real.Rdata
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCORES=24 \
#            Rscript experiments/03-dependence-corrections/03-hac-bandwidth.R [size] [real]
source("R/paths.R")
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
# Pools from pAICc / qpAICc and the seven methods of the paper (no validation fits)
Sys.setenv(POOL_METHOD="ic")
suppressMessages({
    source("R/pooling-functions.R")
    library(foreach)
})
# Parallel backend: doMC (fork-based) on Linux/macOS; on Windows a doParallel socket cluster, whose
# workers load the shared functions and receive the objects of this script before each parallel loop
if(.Platform$OS.type=="windows"){
    suppressMessages(library(doParallel))
    cl <- parallel::makeCluster(nCores())
    registerDoParallel(cl)
    invisible(parallel::clusterCall(cl, setwd, getwd()))
    invisible(parallel::clusterEvalQ(cl, suppressMessages(source("R/pooling-functions.R"))))
} else {
    suppressMessages(library(doMC))
    registerDoMC(nCores())
}
exportToWorkers <- function(){
    if(exists("cl")){
        small <- Filter(function(n) object.size(get(n, globalenv())) < 5e7, ls(globalenv()))
        parallel::clusterExport(cl, small, envir=globalenv())
    }
}
steps <- commandArgs(trailingOnly=TRUE)
if(length(steps)==0){
    steps <- c("size", "real")
}
alphaPool <- 0.05
nReps <- as.integer(Sys.getenv("SIM_REPS_A", 2000))

#### Estimators ####
rankRows <- function(scores){
    t(apply(scores, 1, rank, na.last=TRUE, ties.method="average"))
}

# Per-column ACF (lags 1..lagMax, as stats::acf: demeaned, divisor T); constant columns dropped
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
    list(rho=sweep(acfs, 1, gamma0, "/"), X=X, gamma0=gamma0/obs)
}

kernelFactor <- function(rho, weights){
    # rho: models x lags; weights: lags
    1 + 2 * as.vector(rho %*% weights)
}

bartlettWeights <- function(bandwidth, lags){
    pmax(0, 1 - lags/bandwidth)
}

qsWeights <- function(bandwidth, lags){
    x <- 6*pi*(lags/bandwidth)/5
    25/(12*pi^2*(lags/bandwidth)^2) * (sin(x)/x - cos(x))
}

truncRho <- function(rho, cap=0.97){
    pmin(pmax(rho, -cap), cap)
}

# Andrews (1991) AR(1) plug-in: alpha(q) with equal weights over the models
andrewsBandwidth <- function(rho1, sigma2, obs, kernel=c("bartlett", "qs")){
    kernel <- match.arg(kernel)
    rho1 <- truncRho(rho1)
    s4 <- sigma2^2
    denom <- sum(s4 / (1-rho1)^4)
    if(kernel=="bartlett"){
        alpha1 <- sum(4*rho1^2*s4 / ((1-rho1)^6*(1+rho1)^2)) / denom
        bw <- 1.1447 * (alpha1*obs)^(1/3)
    }
    else{
        alpha2 <- sum(4*rho1^2*s4 / (1-rho1)^8) / denom
        bw <- 1.3221 * (alpha2*obs)^(1/5)
    }
    min(max(bw, 1e-8), obs-1)
}

fA <- function(R){
    obs <- nrow(R)
    lagMax <- floor(4*(obs/100)^(2/9))
    a <- columnACF(R, lagMax)
    max(1, mean(kernelFactor(a$rho, 1 - (1:lagMax)/(lagMax+1))))
}

fB <- function(R, kernel="bartlett"){
    obs <- nrow(R)
    a <- columnACF(R, obs-1)
    rho1 <- a$rho[,1]
    bw <- andrewsBandwidth(rho1, a$gamma0*(1-truncRho(rho1)^2), obs, kernel)
    w <- if(kernel=="bartlett") bartlettWeights(bw, 1:(obs-1)) else qsWeights(bw, 1:(obs-1))
    max(1, mean(kernelFactor(a$rho, w)))
}

fE <- function(R){
    fB(R, "qs")
}

fC <- function(R){
    obs <- nrow(R)
    a <- columnACF(R, 1)
    rho1 <- truncRho(a$rho[,1])
    X <- a$X
    V <- X[-1,, drop=FALSE] - sweep(X[-obs,, drop=FALSE], 2, rho1, "*")
    av <- columnACF(V, obs-2)
    if(ncol(av$X) < ncol(V)){
        return(fB(R))
    }
    bw <- andrewsBandwidth(av$rho[,1], av$gamma0*(1-truncRho(av$rho[,1])^2), obs-1)
    lrvV <- av$gamma0 * kernelFactor(av$rho, bartlettWeights(bw, 1:(obs-2)))
    lrvX <- lrvV / (1-rho1)^2
    max(1, mean(lrvX / a$gamma0))
}

fD <- function(R){
    rho <- truncRho(mean(columnACF(R, 1)$rho[,1]))
    max(1, (1+rho)/(1-rho))
}

fDm <- function(R){
    rho <- truncRho(columnACF(R, 1)$rho[,1])
    max(1, mean((1+rho)/(1-rho)))
}

fDk <- function(R){
    rho <- mean(columnACF(R, 1)$rho[,1])
    rho <- truncRho(rho + (1+3*rho)/nrow(R))
    max(1, (1+rho)/(1-rho))
}

# AR sieve on the pooled ACF: Durbin-Levinson, order by AIC (n = T), f = v_k / (1 - sum phi)^2
fG <- function(R, kMax=NULL, nEff=nrow(R)){
    obs <- nrow(R)
    if(is.null(kMax)){
        kMax <- min(12, floor(obs/4))
    }
    r <- colMeans(columnACF(R, kMax)$rho)
    phi <- numeric(0)
    v <- 1
    best <- list(aic=0, f=1)
    for(k in 1:kMax){
        kappa <- (r[k] - sum(phi * r[(k-1):1][seq_along(phi)])) / v
        if(!is.finite(kappa) || abs(kappa) >= 1){
            break
        }
        phi <- c(phi - kappa*rev(phi), kappa)
        v <- v * (1-kappa^2)
        aic <- nEff*log(v) + 2*k
        if(aic < best$aic){
            best <- list(aic=aic, f=v/(1-sum(phi))^2)
        }
    }
    max(1, min(best$f, (1+0.97)/(1-0.97)))
}

# g2: as g, AIC with n = T (p-1) (the ACF is averaged over p-1 free rank columns)
fG2 <- function(R){
    fG(R, nEff=nrow(R)*(ncol(R)-1))
}

# s: parametric AR(1) x seasonal AR(1), f = (1+phi)/(1-phi) (1+Phi)/(1-Phi), phi and Phi the lag-1 and
#    lag-m ACFs averaged over models, truncated to [0, .97] (needs the seasonal period m)
fS <- function(R, m=12, kendall=FALSE){
    r <- colMeans(columnACF(R, m)$rho)
    if(kendall){
        r[1] <- r[1] + (1+3*r[1])/nrow(R)
    }
    phi <- min(max(r[1], 0), 0.97)
    Phi <- min(max(r[m], 0), 0.97)
    max(1, (1+phi)/(1-phi) * (1+Phi)/(1-Phi))
}

fSk <- function(R){
    fS(R, kendall=TRUE)
}

candidates <- list(a=fA, b=fB, c=fC, d=fD, dm=fDm, dk=fDk, e=fE, g=fG, g2=fG2, s=fS, sk=fSk)

# Mean ranks, range and the critical-distance threshold fStar
rankSummary <- function(scores){
    R <- rankRows(scores)
    list(R=R, means=colMeans(R))
}
fStar <- function(rangeMeans, obs, p, level=1-alphaPool){
    12*obs*rangeMeans^2 / (qtukey(level, p, Inf)^2 * p*(p+1))
}
poolSize <- function(means, obs, f, level=1-alphaPool){
    p <- length(means)
    cd <- qtukey(level, p, Inf) * sqrt(p*(p+1)*f/(12*obs))
    sum(means - min(means) <= cd)
}

#### Part A ####
ar1Matrix <- function(obs, p, rho){
    e <- matrix(rnorm(obs*p), obs, p)
    e[1,] <- e[1,] / sqrt(1-rho^2)
    if(rho==0){
        return(e)
    }
    matrix(stats::filter(e, rho, method="recursive"), obs, p)
}
# Non-AR(1) nulls (burn-in 200): MA(1) theta=.5; AR(2) phi=(1,-.5) (pseudo-cyclic); AR(1) rho=.6 with
# t3 shocks; seasonal AR x_t = .4 x_{t-12} + e_t; (1-.3B)(1-.4B^12) x_t = e_t
otherMatrix <- function(obs, p, dgp){
    burn <- 200
    n <- obs + burn
    e <- switch(dgp, t3=matrix(rt(n*p, 3), n, p), matrix(rnorm(n*p), n, p))
    x <- switch(dgp,
                ma1=e + 0.5*rbind(0, e[-n,, drop=FALSE]),
                ar2=matrix(stats::filter(e, c(1, -0.5), method="recursive"), n, p),
                t3=matrix(stats::filter(e, 0.6, method="recursive"), n, p),
                sar=matrix(stats::filter(e, c(rep(0, 11), 0.4), method="recursive"), n, p),
                ar1sar=matrix(stats::filter(e, c(0.3, rep(0, 10), 0.4, -0.12), method="recursive"), n, p))
    x[(burn+1):n,, drop=FALSE]
}

evaluateReplication <- function(scores){
    rs <- rankSummary(scores)
    c(range=diff(range(rs$means)), sapply(candidates, function(fun) fun(rs$R)))
}

if("size" %in% steps){
    t0 <- Sys.time()
    gridA <- expand.grid(rho=c(0, 0.3, 0.6, 0.9), p=c(5, 15), obs=c(48, 96, 160))
    gridO <- expand.grid(dgp=c("ma1", "ar2", "t3", "sar", "ar1sar"), p=c(5, 15), obs=c(48, 96, 160),
                         stringsAsFactors=FALSE)
    runCell <- function(g, cell, other){
        exportToWorkers()
        res <- foreach(r=seq_len(nReps), .combine=rbind) %dopar% {
            if(other){
                set.seed(50000000 + 1000000*cell + r)
                scores <- c(otherMatrix(g$obs, 1, g$dgp)) + otherMatrix(g$obs, g$p, g$dgp)
            }
            else{
                set.seed(1000000*cell + r)
                scores <- c(ar1Matrix(g$obs, 1, g$rho)) + ar1Matrix(g$obs, g$p, g$rho)
            }
            evaluateReplication(scores)
        }
        res <- as.data.frame(res)
        res$fStar <- fStar(res$range, g$obs, g$p)
        cbind(g[rep(1, nrow(res)),, drop=FALSE], rep=seq_len(nrow(res)), res, row.names=NULL)
    }
    sizeAR <- do.call(rbind, lapply(seq_len(nrow(gridA)), function(cell) runCell(gridA[cell,], cell, FALSE)))
    sizeOther <- do.call(rbind, lapply(seq_len(nrow(gridO)), function(cell) runCell(gridO[cell,], cell, TRUE)))

    # Check: candidate a must reproduce experiments/07-simulation/01-simulation.R Part A (HAC) per replication
    env <- new.env()
    load(resultsPath("simulation-size.Rdata"), envir=env)
    old <- env$sizeResults[env$sizeResults$correction=="hac",]
    key <- function(x) paste(x$rho, x$p, x$obs, x$rep)
    old <- old[match(key(sizeAR), key(old)),]
    check <- c(maxFactorDiff=max(abs(old$factor - sizeAR$a)),
               rejectMismatch=sum(old$rejectPool != (sizeAR$a < sizeAR$fStar)),
               plainMismatch=sum(env$sizeResults$rejectPool[env$sizeResults$correction=="none"][
                   match(key(sizeAR), key(env$sizeResults[env$sizeResults$correction=="none",]))] !=
                       (1 < sizeAR$fStar)))
    print(check)

    cand <- c("plain", names(candidates))
    summariseSize <- function(res, by){
        res$plain <- 1
        agg <- function(fun) aggregate(res[, cand], by=res[, by], FUN=fun)
        list(reject=aggregate(res[, cand] < res$fStar, by=res[, by], FUN=mean),
             meanF=agg(mean), sdF=agg(sd),
             oracle=aggregate(list(f95=res$fStar), by=res[, by], FUN=quantile, probs=0.95))
    }
    tablesAR <- summariseSize(sizeAR, c("rho", "p", "obs"))
    tablesOther <- summariseSize(sizeOther, c("dgp", "p", "obs"))
    save(sizeAR, sizeOther, tablesAR, tablesOther, check, gridA, gridO, nReps,
         file=resultsPath("hac-bandwidth-size.Rdata"))
    print(Sys.time() - t0)
}

#### Real data: Eurostat ####
if("real" %in% steps){
    t0 <- Sys.time()
    datasets <- buildDatasets()
    series <- datasets$eurostat$series
    h <- datasets$eurostat$h
    set.seed(20261013)
    subset <- sort(sample(length(series), 60))
    exportToWorkers()
    scoreList <- foreach(i=subset) %dopar% {
        yIn <- ts(head(as.numeric(series[[i]]), length(series[[i]])-h), start=start(series[[i]]),
                  frequency=frequency(series[[i]]))
        fitted <- fitAllModels(yIn)
        fits <- fitted$fits
        family <- fitted$family[names(fits)]
        fittedValues <- sapply(fits, function(x) as.numeric(fitted(x)))
        errors <- as.numeric(yIn) - fittedValues
        k <- sapply(fits, nparam)
        list(ETS=sapply(fits[family=="ETS"], pAICc), ARIMA=sapply(fits[family=="ARIMA"], pAICc),
             Cross=qpAICcMatrix(errors, k))
    }
    names(scoreList) <- names(series)[subset]
    env <- new.env()
    load(resultsPath("results-eurostat-ic-hac.Rdata"), envir=env)
    realTable <- NULL
    for(s in names(scoreList)){
        stored <- env$results[[s]]
        for(ex in c("ETS", "ARIMA", "Cross")){
            rs <- rankSummary(scoreList[[s]][[ex]])
            obs <- nrow(rs$R)
            fs <- c(plain=1, sapply(candidates, function(fun) fun(rs$R)))
            sizes <- sapply(fs, function(f) poolSize(rs$means, obs, f))
            realTable <- rbind(realTable, data.frame(
                series=s, experiment=ex, p=length(rs$means), candidate=names(fs), f=fs,
                poolSize=sizes, storedF=stored$longRunFactor[ex],
                storedPool=length(stored$pools[[ex]][["0.05"]]), row.names=NULL))
        }
    }
    realCheck <- with(realTable[realTable$candidate=="a",],
                      c(maxFDiff=max(abs(f - storedF)), poolMismatch=sum(poolSize != storedPool)))
    print(realCheck)
    realSummary <- aggregate(cbind(f, poolSize) ~ candidate + experiment, data=realTable,
                             FUN=function(x) c(median=median(x), mean=mean(x)))
    allStoredF <- t(sapply(env$results, function(r) r$longRunFactor[c("ETS", "ARIMA", "Cross")]))
    # Lag-12 autocorrelation of the rank series (mean over models), median over series (Supplement S1.2)
    seasonalACF <- sapply(c("ETS", "ARIMA", "Cross"), function(ex) median(sapply(scoreList, function(s){
        R <- t(apply(s[[ex]], 1, rank))
        mean(apply(R, 2, function(z) acf(z, lag.max=12, plot=FALSE)$acf[13]))
    })))
    cat("Median lag-12 autocorrelation of the rank series:\n"); print(round(seasonalACF, 2))
    save(scoreList, subset, realTable, realSummary, realCheck, allStoredF, seasonalACF,
         file=resultsPath("hac-bandwidth-real.Rdata"))
    print(Sys.time() - t0)
}
if(exists("cl")) parallel::stopCluster(cl)
