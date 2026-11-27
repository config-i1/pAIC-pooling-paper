#### table-functions.R -- helpers shared by the scripts that write tables ####
# What:    Experiment names and labels, number formatting, loading of the saved metrics, bolding
#          of the best value, cluster-robust standard errors and the accuracy summary (quartiles,
#          mean, average rank, relative geometric mean against IC Selection with a 95% CI, share
#          of series better than IC Selection) used by the accuracy tables.
# Usage:   source("R/table-functions.R") after source("R/pooling-functions.R"); used by
#          experiments/03-dependence-corrections/02-sk-compare.R, experiments/04-significance-level/01-alpha-path.R,
#          experiments/06-capacity-planning/capacity-planning.R and experiments/09-tables-figures/01-tables-figures.R.
source("R/paths.R")

experiments <- c("ETS", "ARIMA", "Cross")
experimentLabels <- c(ETS="ETS family", ARIMA="ARIMA family", Cross="Across families (qpAICc)")
fmt <- function(x, digits=3) formatC(x, format="f", digits=digits)
loadMetrics <- function(d){
    e <- new.env()
    load(resultsPath(paste0("metrics-", d, ".Rdata")), envir=e)
    e
}
# Bold the best entry of a numeric vector
boldBest <- function(x, digits=3, best=min){
    out <- fmt(x, digits)
    isBest <- fmt(x, digits)==fmt(best(x), digits)
    out[isBest] <- paste0("\\textbf{", out[isBest], "}")
    out
}

#### Accuracy summaries (used by the accuracy tables and the alpha-path analysis) ####
# Cluster-robust (by country) standard error of a mean; clusters=NULL gives the iid one
meanSE <- function(x, clusters=NULL){
    n <- length(x)
    if(is.null(clusters)){
        return(c(se=sd(x) / sqrt(n), df=n-1))
    }
    g <- length(unique(clusters))
    u <- tapply(x - mean(x), clusters, sum)
    c(se=sqrt(g / (g-1) * sum(u^2)) / n, df=g-1)
}
accuracyTable <- function(M, clusters=NULL){
    # M: series x methods; relative geometric mean against IC Selection with 95% CI
    logRel <- log(M / M[, "IC Selection"])
    relCI <- sapply(colnames(M), function(m){
        if(m=="IC Selection") return(c(1, 1, 1))
        s <- meanSE(logRel[, m], clusters)
        exp(mean(logRel[, m]) + c(0, -1, 1) * qt(0.975, s["df"]) * s["se"])
    })
    ranks <- t(apply(M, 1, rank))
    list(Q1=apply(M, 2, quantile, 0.25), Median=apply(M, 2, median), Mean=colMeans(M),
         Q3=apply(M, 2, quantile, 0.75), Rank=colMeans(ranks), Rel=relCI[1,],
         RelLow=relCI[2,], RelHigh=relCI[3,], Win=colMeans(M < M[, "IC Selection"]) * 100)
}
