#### experiments/07-simulation/01-simulation.R -- Monte Carlo study of the pooling procedure (optional) ####
# What:    Monte Carlo study of the Supplementary Material (Sections S1 and S2).
#          Part A (size): empirical size of the Nemenyi/MCB pooling test (greybox::rmcb), plain
#            and dependence-corrected (correction="hac"), on T x p score matrices generated
#            under the null of equal models: score = common AR(1) shock + model-specific AR(1)
#            component, rho in {0, 0.3, 0.6, 0.9}, p in {5, 15}, T in {48, 96, 160}.
#          Part B (pooling with a known DGP): monthly series from ETS(A,N,A), ETS(A,Ad,A),
#            ETS(M,A,M) (DGP inside the 15-model ETS pool), ETS(M,A,M) with MAM and MAdM removed
#            from the pool, and the seasonal "airline" ARIMA(0,1,1)(0,1,1)_12 (DGP outside the
#            pool); T in {60, 160}, h = 12; 0, 5 or 15 added non-seasonal ARIMA models (poor
#            candidates); plain and HAC pooling test. Reports pool size, oracle retention,
#            false inclusion/exclusion, stability, accuracy of the seven methods, regret
#            relative to the best top-k-by-AICc subset, and the in-sample theory check
#            (Equation (16) of the paper).
# Inputs:  none (all data are simulated; seeds are fixed per cell and replication)
# Outputs: results/07-simulation/simulation-size.Rdata     (Part A: per-replication results and summary `sizeTable`)
#          results/07-simulation/simulation-raw/<dgp>-T<obs>.Rdata (Part B fits; intermediate, about 0.6 GB,
#                                              can be deleted after the analysis step)
#          results/07-simulation/simulation-pooling.Rdata  (Part B: per-series data frame `perSeries`,
#                                              summaries `poolTable`, `accuracyTable`, `regretTable`,
#                                              `theoryTable`, exclusion counts `excluded`)
#          results/07-simulation/summary-simulation.txt    (plain-text tables)
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCORES=30 \
#            Rscript experiments/07-simulation/01-simulation.R [size] [fit] [analyse]   (from the repository root;
#            all three steps if none are given)
#          SIM_REPS_A (default 2000) and SIM_REPS_B (default 1000) set the numbers of replications.
#          Runtime with 30 workers: about 25 min (size 6 min, fits 13 min, analysis 4 min).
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
    steps <- c("size", "fit", "analyse")
}
nRepsA <- as.integer(Sys.getenv("SIM_REPS_A", 2000))
nRepsB <- as.integer(Sys.getenv("SIM_REPS_B", 1000))
alphaPool <- 0.05
corrections <- c("hac", "none")
rawDir <- resultsPath("simulation-raw")
dir.create(rawDir, showWarnings=FALSE, recursive=TRUE)

#### Part A: size of the pooling test under the null ####
# AR(1) columns with a stationary start (unit innovation variance)
ar1Matrix <- function(obs, p, rho){
    e <- matrix(rnorm(obs*p), obs, p)
    e[1,] <- e[1,] / sqrt(1-rho^2)
    if(rho==0){
        return(e)
    }
    matrix(stats::filter(e, rho, method="recursive"), obs, p)
}

# Exchangeable null: every model = common AR(1) shock + own AR(1) component, same rho.
# (The common shock cancels in the within-observation ranks used by rmcb(); it is kept to show this.)
sizeReplication <- function(obs, p, rho){
    scores <- c(ar1Matrix(obs, 1, rho)) + ar1Matrix(obs, p, rho)
    colnames(scores) <- paste0("M", 1:p)
    out <- NULL
    for(correction in corrections){
        test <- rmcb(scores, level=1-alphaPool, outplot="none", correction=correction)
        poolSize <- sum(test$groups[,1])
        pairs <- test$methods[upper.tri(test$methods)]
        out <- rbind(out, data.frame(correction=correction, poolSize=poolSize,
                                     rejectPool=poolSize < p,
                                     pairRejection=mean(!pairs),
                                     rejectFriedman=test$p.value < alphaPool,
                                     factor=test$factor))
    }
    out
}

if("size" %in% steps){
    gridA <- expand.grid(rho=c(0, 0.3, 0.6, 0.9), p=c(5, 15), obs=c(48, 96, 160))
    sizeResults <- NULL
    for(cell in seq_len(nrow(gridA))){
        g <- gridA[cell,]
        exportToWorkers()
        res <- foreach(r=seq_len(nRepsA), .combine=rbind) %dopar% {
            set.seed(1000000*cell + r)
            cbind(rep=r, sizeReplication(g$obs, g$p, g$rho))
        }
        sizeResults <- rbind(sizeResults, cbind(g[rep(1, nrow(res)),], res))
    }
    rownames(sizeResults) <- NULL
    sizeTable <- aggregate(cbind(rejectPool, pairRejection, rejectFriedman, poolSize, factor) ~
                               correction + rho + p + obs, data=sizeResults, FUN=mean)
    sizeTable <- sizeTable[order(sizeTable$correction, sizeTable$p, sizeTable$obs, sizeTable$rho),]
    save(sizeResults, sizeTable, gridA, nRepsA, file=resultsPath("simulation-size.Rdata"))
}

#### Part B: data generating processes ####
dgps <- c("ANA", "AAdA", "MAM", "airline")
obsGrid <- c(60, 160)
h <- 12
m <- 12
nPaths <- 1000   # independent continuations used for the conditional mean of the holdout

# Parameter ranges (drawn once per replication; series A and B of a replication share them)
drawParameters <- function(dgp){
    phase <- runif(1, 0, 2*pi)
    season <- sin(2*pi*(1:m)/m + phase)
    switch(dgp,
           ANA=list(l0=1000, b0=0, phi=1, alpha=runif(1, 0.05, 0.5), beta=0,
                    gamma=runif(1, 0.01, 0.2), s0=runif(1, 100, 300)*season, sigma=runif(1, 20, 60)),
           AAdA={
               alpha <- runif(1, 0.05, 0.5)
               list(l0=1000, b0=runif(1, 2, 10), phi=runif(1, 0.85, 0.98), alpha=alpha,
                    beta=min(runif(1, 0.01, 0.1), alpha), gamma=runif(1, 0.01, 0.2),
                    s0=runif(1, 100, 300)*season, sigma=runif(1, 20, 60))
           },
           MAM={
               alpha <- runif(1, 0.05, 0.3)
               list(l0=1000, b0=runif(1, 2, 10), phi=1, alpha=alpha,
                    beta=min(runif(1, 0.005, 0.05), alpha), gamma=runif(1, 0.01, 0.15),
                    s0=1 + runif(1, 0.1, 0.3)*season, sigma=runif(1, 0.02, 0.06))
           },
           airline=list(theta=runif(1, -0.7, -0.3), Theta=runif(1, -0.7, -0.3),
                        s0=runif(1, 100, 300)*season, sigma=runif(1, 20, 60)))
}

# Simulates obsIn + h observations in nPaths + 1 columns. All columns share the in-sample
# errors and differ in the holdout errors: column 1 is the series used, columns 2.. give the
# conditional distribution of the holdout given the in-sample path.
simulatePaths <- function(dgp, par, obsIn, h, nPaths){
    burn <- ifelse(dgp=="airline", 2*m, 0)
    nIn <- burn + obsIn
    nCol <- nPaths + 1
    E <- rbind(matrix(rnorm(nIn, 0, par$sigma), nIn, nCol),
               matrix(rnorm(h*nCol, 0, par$sigma), h, nCol))
    Y <- matrix(NA, nIn + h, nCol)
    if(dgp=="airline"){
        # (1-B)(1-B^12) y_t = (1 + theta B)(1 + Theta B^12) e_t, started from a seasonal pattern
        Y[1:(m+1),] <- 1000 + par$s0[(0:m) %% m + 1]
        E[1:(m+1),] <- 0
        for(t in (m+2):(nIn+h)){
            Y[t,] <- Y[t-1,] + Y[t-m,] - Y[t-m-1,] + E[t,] + par$theta*E[t-1,] +
                par$Theta*E[t-m,] + par$theta*par$Theta*E[t-m-1,]
        }
    }
    else{
        l <- rep(par$l0, nCol)
        b <- rep(par$b0, nCol)
        S <- matrix(par$s0, m, nCol)
        for(t in 1:(nIn+h)){
            j <- (t-1) %% m + 1
            s <- S[j,]
            e <- E[t,]
            if(dgp=="MAM"){
                # ETS(M,A,M): y = (l+b) s (1+e)
                lb <- l + b
                Y[t,] <- lb * s * (1 + e)
                l <- lb * (1 + par$alpha*e)
                b <- b + lb * par$beta * e
                S[j,] <- s * (1 + par$gamma*e)
            }
            else{
                # ETS(A,Ad,A) (ANA: b0 = beta = 0): y = l + phi b + s + e
                Y[t,] <- l + par$phi*b + s + e
                l <- l + par$phi*b + par$alpha*e
                b <- par$phi*b + par$beta*e
                S[j,] <- s + par$gamma*e
            }
        }
    }
    Y[(burn+1):(nIn+h),, drop=FALSE]
}

#### Part B: candidate models ####
# Poor candidates: 15 non-seasonal ARIMA models (the first 8 are the non-seasonal entries of
# arimaOrders in R/pooling-functions.R). "+5" uses the first 5, "+15" all of them.
nonSeasonal <- function(ar, i, ma, constant){
    list(orders=list(ar=c(ar,0), i=c(i,0), ma=c(ma,0)), constant=constant)
}
poorOrders <- c(arimaOrders[c(1:5, 11:13)],
                list(nonSeasonal(0,1,0,FALSE), nonSeasonal(1,1,0,FALSE), nonSeasonal(2,1,0,FALSE),
                     nonSeasonal(2,1,1,FALSE), nonSeasonal(1,0,0,TRUE), nonSeasonal(2,0,0,TRUE),
                     nonSeasonal(0,1,0,TRUE)))
poorNames <- sapply(poorOrders, function(a){
    paste0("ARIMA(", a$orders$ar[1], ",", a$orders$i[1], ",", a$orders$ma[1], ")",
           ifelse(a$constant, " with drift", ""))
})
extraSizes <- c(0, 5, 15)

# Fits the 15 ETS and 15 poor models exactly as fitAllModels() does (adam/msarima, holdout=TRUE)
fitCandidates <- function(y, h, full=TRUE){
    tryFit <- function(expr){
        tryCatch(suppressWarnings(expr), error=function(e) NULL)
    }
    fits <- c(lapply(etsPool, function(model) tryFit(adam(y, model, lags=m, h=h, holdout=TRUE))),
              lapply(poorOrders, function(a) tryFit(msarima(y, orders=a$orders, constant=a$constant,
                                                            lags=c(1,m), h=h, holdout=TRUE))))
    names(fits) <- c(etsPool, poorNames)
    failed <- names(fits)[sapply(fits, is.null)]
    if(length(failed) > 0){
        return(list(failed=failed))
    }
    scores <- sapply(fits, pAICc)
    if(any(!is.finite(scores))){
        return(list(failed="non-finite pAICc"))
    }
    out <- list(failed=character(0), scores=scores)
    if(full){
        yIn <- head(as.numeric(y), length(y)-h)
        out$forecasts <- sapply(fits, function(x) as.numeric(forecast(x, h=h)$mean))
        out$errorsIn <- yIn - sapply(fits, function(x) as.numeric(fitted(x)))
        out$AICc <- sapply(fits, AICc)
        out$k <- sapply(fits, nparam)
    }
    out
}

# One replication: series A (all metrics) and series B (same DGP and parameters, independent
# errors; used only for the stability of the pool). If series A or B has a non-positive value,
# the errors are redrawn; after 20 such redraws the parameters are redrawn as well (both counted).
simulationReplication <- function(dgp, obsIn){
    par <- drawParameters(dgp)
    redraws <- 0
    parameterRedraws <- 0
    repeat{
        paths <- simulatePaths(dgp, par, obsIn, h, nPaths)
        seriesB <- simulatePaths(dgp, par, obsIn, h, 0)[,1]
        if(all(paths[,1] > 0) && all(seriesB > 0)){
            break
        }
        redraws <- redraws + 1
        if(redraws %% 20 == 0){
            par <- drawParameters(dgp)
            parameterRedraws <- parameterRedraws + 1
        }
    }
    y <- ts(paths[,1], frequency=m)
    holdoutPaths <- tail(paths[,-1], h)
    fitA <- fitCandidates(y, h)
    fitB <- fitCandidates(ts(seriesB, frequency=m), h, full=FALSE)
    list(par=par, redraws=redraws, parameterRedraws=parameterRedraws, yIn=head(paths[,1], obsIn), yOut=tail(paths[,1], h),
         mu=rowMeans(holdoutPaths), v=apply(holdoutPaths, 1, var), A=fitA, B=fitB)
}

if("fit" %in% steps){
    for(d in seq_along(dgps)){
        for(obsIn in obsGrid){
            exportToWorkers()
            raw <- foreach(r=seq_len(nRepsB)) %dopar% {
                set.seed(100000*(10*d + which(obsGrid==obsIn)) + r)
                simulationReplication(dgps[d], obsIn)
            }
            save(raw, file=paste0(rawDir, "/", dgps[d], "-T", obsIn, ".Rdata"))
        }
    }
}

#### Part B: analysis ####
# Scenarios: the DGP, the candidate set (before poor models) and the relevant set (models that
# nest or equal the DGP within the admissible parameter space of adam(): beta=0, b0=0 and
# phi=1 are admissible). Relevant sets are not defined when the DGP is outside the pool.
scenarios <- list(
    "ANA"=list(dgp="ANA", models=etsPool, relevant=c("ANA", "AAA", "AAdA"), oracle="ANA"),
    "AAdA"=list(dgp="AAdA", models=etsPool, relevant="AAdA", oracle="AAdA"),
    "MAM"=list(dgp="MAM", models=etsPool, relevant=c("MAM", "MAdM"), oracle="MAM"),
    "MAM-out"=list(dgp="MAM", models=setdiff(etsPool, c("MAM", "MAdM")), relevant=NULL, oracle=NULL),
    "airline"=list(dgp="airline", models=etsPool, relevant=NULL, oracle=NULL)
)

# Moments of the pooled (S) and excluded (N) combinations
decomposition <- function(errors, w, pool){
    inPool <- names(w) %in% pool
    Omega <- sum(w[inPool])
    eS <- errors[, inPool, drop=FALSE] %*% (w[inPool]/Omega)
    eN <- errors[, !inPool, drop=FALSE] %*% (w[!inPool]/(1-Omega))
    MS <- mean(eS^2); MN <- mean(eN^2); C <- mean(eS*eN)
    c(Omega=Omega, r=MN/MS, rho=C/sqrt(MS*MN), D=((1-Omega)*MN + 2*Omega*C - (1+Omega)*MS)/MS)
}

poolOf <- function(scores, correction){
    test <- rmcb(scores, level=1-alphaPool, outplot="none", correction=correction)
    list(pool=rownames(test$groups)[test$groups[,1]], factor=test$factor)
}

jaccard <- function(a, b){
    length(intersect(a, b)) / length(union(a, b))
}

# All metrics for one series, one candidate set and one correction
analyseSeries <- function(x, models, relevant, oracle, poor, correction){
    A <- x$A
    scale <- sqrt(mean(diff(x$yIn)^2))
    F <- A$forecasts[, models, drop=FALSE]
    ics <- A$AICc[models]
    test <- poolOf(A$scores[, models, drop=FALSE], correction)
    pool <- test$pool
    poolB <- poolOf(x$B$scores[, models, drop=FALSE], correction)$pool
    comb <- combineMethods(F, ics, NULL, pool)
    rmsse <- sqrt(colMeans((x$yOut - comb)^2)) / scale
    emse <- colMeans((x$mu - comb)^2 + x$v) / scale^2
    # Expected-loss oracle: candidate closest to the conditional mean of the holdout
    eloss <- colMeans((F - x$mu)^2)
    eloOracle <- models[which.min(eloss)]
    # Best feasible subset: top-k models by AICc, combined by the mean, best k on the holdout
    ord <- order(ics)
    subsetRMSSE <- sapply(seq_along(models), function(k)
        sqrt(mean((x$yOut - rowMeans(F[, ord[1:k], drop=FALSE]))^2)) / scale)
    irrelevant <- setdiff(models, relevant)
    out <- data.frame(correction=correction, p=length(models), poolSize=length(pool),
                      factor=test$factor,
                      oracleIn=if(is.null(oracle)) NA else oracle %in% pool,
                      eloOracleIn=eloOracle %in% pool,
                      eloOracleIsSelected=eloOracle==models[which.min(ics)],
                      falseInclusion=if(is.null(relevant)) NA else mean(irrelevant %in% pool),
                      falseExclusion=if(is.null(relevant)) NA else mean(!(relevant %in% pool)),
                      poorInclusion=if(length(poor)==0) NA else mean(poor %in% pool),
                      jaccard=jaccard(pool, poolB),
                      bestSubset=min(subsetRMSSE), bestK=which.min(subsetRMSSE))
    out <- cbind(out, t(setNames(rmsse, paste0("RMSSE.", methodsNames))),
                 t(setNames(emse, paste0("EMSE.", methodsNames))))
    # Theory check for the Mean operator (S = pool): in-sample prediction, hold-out and
    # expected (conditional-mean) outcomes; and the same with S = the relevant set
    w <- setNames(rep(1/length(models), length(models)), models)
    theory <- c(OmegaIn=NA, rIn=NA, rhoIn=NA, DIn=NA, DOut=NA, DExp=NA, DInRel=NA, DOutRel=NA, DExpRel=NA)
    if(length(pool) < length(models)){
        inS <- decomposition(A$errorsIn[, models, drop=FALSE], w, pool)
        theory[c("OmegaIn", "rIn", "rhoIn", "DIn")] <- inS
        theory["DOut"] <- decomposition(x$yOut - F, w, pool)["D"]
        theory["DExp"] <- decomposition(x$mu - F, w, pool)["D"]
    }
    if(!is.null(relevant)){
        theory["DInRel"] <- decomposition(A$errorsIn[, models, drop=FALSE], w, relevant)["D"]
        theory["DOutRel"] <- decomposition(x$yOut - F, w, relevant)["D"]
        theory["DExpRel"] <- decomposition(x$mu - F, w, relevant)["D"]
    }
    cbind(out, t(theory))
}

# Geometric mean ratio to a reference with a 95% t-interval (on the log scale)
geoRatio <- function(x, ref){
    l <- log(x / ref)
    se <- sd(l) / sqrt(length(l))
    exp(mean(l) + c(est=0, lo=-1.96, hi=1.96) * se)
}

if("analyse" %in% steps){
    perSeries <- NULL
    excluded <- NULL
    for(sc in names(scenarios)){
        s <- scenarios[[sc]]
        for(obsIn in obsGrid){
            load(paste0(rawDir, "/", s$dgp, "-T", obsIn, ".Rdata"))
            ok <- sapply(raw, function(x) length(x$A$failed)==0 && length(x$B$failed)==0)
            excluded <- rbind(excluded, data.frame(
                scenario=sc, obs=obsIn, replications=length(raw), excluded=sum(!ok),
                redraws=sum(sapply(raw, "[[", "redraws")),
                repsWithRedraw=sum(sapply(raw, "[[", "redraws") > 0),
                parameterRedraws=sum(sapply(raw, "[[", "parameterRedraws")),
                failures=paste(names(table(unlist(lapply(raw, function(x) c(x$A$failed, x$B$failed))))),
                               collapse=", ")))
            exportToWorkers()
            rows <- foreach(r=which(ok), .combine=rbind) %dopar% {
                res <- NULL
                for(extra in extraSizes){
                    poor <- head(poorNames, extra)
                    for(correction in corrections){
                        res <- rbind(res, cbind(scenario=sc, obs=obsIn, extra=extra, rep=r,
                                                analyseSeries(raw[[r]], c(s$models, poor), s$relevant,
                                                              s$oracle, poor, correction)))
                    }
                }
                res
            }
            perSeries <- rbind(perSeries, rows)
            rm(raw)
        }
    }
    rownames(perSeries) <- NULL
    cellKeys <- c("scenario", "obs", "extra", "correction")
    cells <- split(perSeries, perSeries[, cellKeys], drop=TRUE, lex.order=TRUE)
    cellInfo <- function(z) z[1, cellKeys]

    poolTable <- do.call(rbind, lapply(cells, function(z){
        cbind(cellInfo(z), n=nrow(z), p=z$p[1], poolSize=mean(z$poolSize), factor=mean(z$factor),
              oracleIn=mean(z$oracleIn), eloOracleIn=mean(z$eloOracleIn),
              falseInclusion=mean(z$falseInclusion), falseExclusion=mean(z$falseExclusion),
              poorInclusion=mean(z$poorInclusion), jaccard=mean(z$jaccard))
    }))
    accuracyTable <- do.call(rbind, lapply(cells, function(z){
        do.call(rbind, lapply(methodsNames, function(mn){
            x <- z[[paste0("RMSSE.", mn)]]
            ref <- z[["RMSSE.IC Selection"]]
            g <- geoRatio(x, ref)
            ge <- geoRatio(z[[paste0("EMSE.", mn)]], z[["EMSE.IC Selection"]])
            cbind(cellInfo(z), method=mn, meanRMSSE=mean(x), medianRMSSE=median(x),
                  relGeo=g[1], relGeoLo=g[2], relGeoHi=g[3],
                  relEMSE=ge[1], relEMSELo=ge[2], relEMSEHi=ge[3])
        }))
    }))
    regretTable <- do.call(rbind, lapply(cells, function(z){
        do.call(rbind, lapply(methodsNames, function(mn){
            d <- z[[paste0("RMSSE.", mn)]] - z$bestSubset
            cbind(cellInfo(z), method=mn, regret=mean(d), regretSE=sd(d)/sqrt(length(d)),
                  regretMedian=median(d))
        }))
    }))
    agree <- function(pred, outcome){
        keep <- is.finite(pred) & is.finite(outcome)
        c(n=sum(keep), agree=mean(sign(pred[keep])==sign(outcome[keep])))
    }
    theoryTable <- do.call(rbind, lapply(cells, function(z){
        hold <- agree(z$DIn, z$DOut)
        expd <- agree(z$DIn, z$DExp)
        rel <- agree(z$DInRel, z$DOutRel)
        relExp <- agree(z$DInRel, z$DExpRel)
        cbind(cellInfo(z), nPool=hold["n"], predictedGain=mean(z$DIn > 0, na.rm=TRUE),
              holdoutGain=mean(z$DOut > 0, na.rm=TRUE), agreeHoldout=hold["agree"],
              agreeExpected=expd["agree"], agreeHoldoutRel=rel["agree"], agreeExpectedRel=relExp["agree"],
              OmegaIn=mean(z$OmegaIn, na.rm=TRUE), rIn=median(z$rIn, na.rm=TRUE),
              rhoIn=median(z$rhoIn, na.rm=TRUE))
    }))
    for(tab in c("poolTable", "accuracyTable", "regretTable", "theoryTable")){
        x <- get(tab)
        rownames(x) <- NULL
        assign(tab, x)
    }
    save(perSeries, poolTable, accuracyTable, regretTable, theoryTable, excluded, scenarios,
         poorNames, nRepsB, file=resultsPath("simulation-pooling.Rdata"))

    # Plain-text summary
    fmtTable <- function(x){
        x[] <- lapply(x, function(v) if(is.numeric(v)) round(v, 3) else v)
        capture.output(print(x, row.names=FALSE))
    }
    out <- c("==== Part A: size of the pooling test (rejection = pool smaller than p) ====")
    if(file.exists(resultsPath("simulation-size.Rdata"))){
        load(resultsPath("simulation-size.Rdata"))
        out <- c(out, fmtTable(sizeTable))
    }
    out <- c(out, "", "==== Part B: excluded replications ====", fmtTable(excluded),
             "", "==== Part B: pools ====", fmtTable(poolTable),
             "", "==== Part B: accuracy (relative to IC Selection, geometric mean) ====",
             fmtTable(accuracyTable),
             "", "==== Part B: regret over the best top-k-by-AICc mean ====", fmtTable(regretTable),
             "", "==== Part B: theory check (Mean operator) ====", fmtTable(theoryTable))
    writeLines(out, resultsPath("summary-simulation.txt"))
}
if(exists("cl")) parallel::stopCluster(cl)
