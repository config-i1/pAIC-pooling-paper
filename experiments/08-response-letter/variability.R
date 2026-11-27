#### experiments/08-response-letter/variability.R -- OPTIONAL, response letter only ####
# What:    Variability / tail risk of RMSSE across series for the pooled and unpooled
#          combinations and the IC-based methods (alpha=0.05): standard deviation, IQR, upper
#          quantiles, maximum, regret relative to the best method per series, and the ratio
#          to IC Weights. Used only in the response to the reviewers, not in the paper.
#          Note: it reads the metrics of the runs WITHOUT the dependence correction.
# Inputs:  results/01-accuracy/metrics-{eurostat,eurostatPreCOVID,tourism}.Rdata (from experiments/01-accuracy/02-metrics.R)
# Outputs: printed to the console only
# Usage:   Rscript experiments/08-response-letter/variability.R   (from the repository root)
source("R/paths.R")
for(d in c("eurostat", "eurostatPreCOVID", "tourism")){
    load(resultsPath(paste0("metrics-", d, ".Rdata")))
    for(ex in c("ETS", "ARIMA", "Cross")){
        M <- RMSSE[,,ex,"0.05"]
        best <- apply(M, 1, min)
        regret <- M / best
        relICW <- M / M[,"IC Weights"]
        tab <- cbind(sd=apply(M, 2, sd), IQR=apply(M, 2, IQR),
                     q90=apply(M, 2, quantile, 0.9), q95=apply(M, 2, quantile, 0.95),
                     max=apply(M, 2, max),
                     regretMean=colMeans(regret), regretQ90=apply(regret, 2, quantile, 0.9),
                     shareRegret1.5=colMeans(regret > 1.5),
                     relICWq10=apply(relICW, 2, quantile, 0.1), relICWq90=apply(relICW, 2, quantile, 0.9))
        cat("==== ", d, " / ", ex, "\n", sep="")
        print(round(tab[c("IC Selection", "IC Weights", "Mean", "Median", "Pool Mean", "Pool Median"),], 3))
    }
}
