#### experiments/05-pool-statistics/pool-stats.R -- pool sizes and concentration of the information criterion weights ####
# What:    For each dataset and experiment (ETS, ARIMA, Cross) at alpha = 0.05: number of
#          candidates, pool size, and for the IC weights the weight of the best model, the
#          effective number of models 1/sum(w^2), the weight outside the pool 1-Omega and the
#          share of series in which it is numerically zero (< 1e-8). The models are refitted to
#          recover the IC weights (they are not stored); the pools are taken from the results.
#          IC weights as in experiments/02-theory-check/01-theory-check.R: AICc within families, mean qpAICc across.
# Inputs:  data/*, results/01-accuracy/results-<dataset>.Rdata (from experiments/01-accuracy/01-fit-models.R)
# Outputs: results/05-pool-statistics/pool-stats.Rdata (data frame `poolStats`, one row per series and experiment),
#          results/05-pool-statistics/pool-stats.txt (summary), results/tables/revision-pools.tex (tab:pools)
#          The refit is skipped when results/05-pool-statistics/pool-stats.Rdata exists (delete it to recompute).
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCORES=30 \
#            Rscript experiments/05-pool-statistics/pool-stats.R   (from the repository root)
source("R/paths.R")
suppressMessages({
    source("R/pooling-functions.R")
    library(zoo)
    library(doMC)
})
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
registerDoMC(nCores())

seriesList <- buildDatasets()

poolStats1 <- function(y, h, pools){
    fitted <- fitAllModels(y, h)
    fits <- fitted$fits; family <- fitted$family
    errorsIn <- fitted$yInSample - sapply(fits, function(x) as.numeric(fitted(x)))
    k <- sapply(fits, nparam)
    ICs <- list(ETS=sapply(fits[family=="ETS"], AICc),
                ARIMA=sapply(fits[family=="ARIMA"], AICc),
                Cross=colMeans(qpAICcMatrix(errorsIn, k)))
    do.call(rbind, lapply(names(ICs), function(ex){
        w <- icWeights(ICs[[ex]])
        pool <- pools[[ex]][["0.05"]]
        data.frame(experiment=ex, p=length(w), q=length(pool), wBest=max(w),
                   effN=1/sum(w^2), excluded=sum(w[!(names(w) %in% pool)]))
    }))
}

if(!file.exists(resultsPath("pool-stats.Rdata"))){
poolStats <- NULL
for(d in c("eurostat", "eurostatPreCOVID")){
    load(resultsPath(paste0("results-", d, ".Rdata")))
    pools <- lapply(results, "[[", "pools")
    h <- seriesList[[d]]$h
    out <- foreach(i=seq_along(seriesList[[d]]$series)) %dopar% {
        tryCatch(poolStats1(seriesList[[d]]$series[[i]], h, pools[[i]]), error=function(e) NULL)
    }
    out <- do.call(rbind, Map(function(x, i) if(!is.null(x)) cbind(dataset=d, series=i, x), out, seq_along(out)))
    poolStats <- rbind(poolStats, out)
}
rownames(poolStats) <- NULL
save(poolStats, file=resultsPath("pool-stats.Rdata"))
}
load(resultsPath("pool-stats.Rdata"))

summ <- do.call(rbind, lapply(split(poolStats, list(poolStats$dataset, poolStats$experiment)), function(x){
    data.frame(dataset=x$dataset[1], experiment=x$experiment[1], n=nrow(x), p=max(x$p),
               qMean=mean(x$q), qMedian=median(x$q), wBestMean=mean(x$wBest),
               wBestMedian=median(x$wBest), effNMean=mean(x$effN), effNMedian=median(x$effN),
               excludedZero=mean(x$excluded < 1e-8), excludedMedian=median(x$excluded),
               excludedMedianNonzero=median(x$excluded[x$excluded >= 1e-8]))
}))
rownames(summ) <- NULL
sink(resultsPath("pool-stats.txt"))
print(summ, digits=3)
sink()
print(summ, digits=3)

#### LaTeX table (tab:pools) ####
fmtExcl <- function(x) ifelse(x < 0.01, "$<0.01$", formatC(x, format="f", digits=2))
rowsOf <- function(d){
    labels <- c(ETS="ETS family", ARIMA="ARIMA family", Cross="Across families (qpAICc)")
    sapply(names(labels), function(ex){
        s <- summ[summ$dataset==d & summ$experiment==ex, ]
        paste0(labels[ex], " & ", s$p, " & ", formatC(s$qMean, format="f", digits=2), " & ",
               formatC(s$wBestMean, format="f", digits=2), " & ", formatC(s$effNMean, format="f", digits=2), " & ",
               round(100*s$excludedZero), " & ", fmtExcl(s$excludedMedianNonzero), " \\\\")
    })
}
tex <- c("\\begin{table}[!htbp]\\footnotesize",
         "\\centering",
         "\\caption{Pools and IC weights at $\\alpha=0.05$, means over series. Effective: $1/\\sum w_i^2$; $1-\\Omega$: IC weight outside the pool.}",
         "\\label{tab:pools}",
         "\\renewcommand{\\arraystretch}{0.85}",
         "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{lrrrrrr}",
         "\\toprule",
         " & & & \\multicolumn{4}{c}{IC Weights} \\\\",
         "\\cmidrule{4-7}",
         " & Candidates & Pool size & Best & Effective & $1-\\Omega \\approx 0$ (\\%) & Median $1-\\Omega$ \\\\",
         "\\midrule",
         rowsOf("eurostat"),
         "\\bottomrule",
         "\\end{tabular}",
         "\\end{table}")
writeLines(tex, tablePath("revision-pools.tex"))
