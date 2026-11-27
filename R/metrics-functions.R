#### metrics-functions.R -- accuracy metrics and text summary of one results file ####
# What:    analyseDataset(d) computes RMSSE and SAME per series, method, experiment and alpha from
#          the results of a pooling run and writes a plain-text summary (accuracy quartiles, ranks,
#          Nemenyi test on RMSSE, pool sizes, alpha sensitivity, pool composition, capacity planning
#          and the long-run variance factors of the dependence correction).
#          RMSSE is scaled by sqrt(mean(diff(y)^2)) and SAME by mean(abs(diff(y))), both in-sample.
# Inputs:  results/<experiment>/results-<d>.Rdata
# Outputs: results/<experiment>/metrics-<d>.Rdata, results/<experiment>/summary-<d>.txt
#          (results/01-accuracy for the plain and -hac runs, results/03-dependence-corrections for -sk)
# Usage:   source("R/metrics-functions.R"); used by experiments/01-accuracy/02-metrics.R and
#          experiments/03-dependence-corrections/01-sk-correction.R.
source("R/paths.R")
suppressMessages({
    library(greybox)
})
source("R/pooling-functions.R")

serviceLevels <- c(0.90, 0.95, 0.99)

analyseDataset <- function(d, plots=FALSE){
    load(resultsPath(paste0("results-", d, ".Rdata")))
    ok <- sapply(results, function(r) is.null(r$error))
    out <- c(paste0("==== ", d, ": ", sum(ok), " of ", length(ok), " series, h=", h, " ===="))
    if(any(!ok)){
        out <- c(out, paste("Errors:", paste(unique(sapply(results[!ok], "[[", "error")), collapse="; ")))
    }
    results <- results[ok]; holdout <- holdout[ok]; inSample <- inSample[ok]
    nSeries <- length(results)
    failed <- table(unlist(lapply(results, "[[", "failed")))
    out <- c(out, paste("Failed fits (model: count):",
                        ifelse(length(failed)==0, "none", paste(names(failed), failed, sep=": ", collapse=", "))))

    rmsseScale <- sapply(inSample, function(y) sqrt(mean(diff(y)^2)))
    sameScale <- sapply(inSample, function(y) mean(abs(diff(y))))
    # errors: series x h x methods x experiments x alphas
    errors <- simplify2array(lapply(seq_len(nSeries), function(i) holdout[[i]] - results[[i]]$mean))
    errors <- aperm(errors, c(5,1,2,3,4))
    RMSSE <- sqrt(apply(errors^2, c(1,3,4,5), mean)) / rmsseScale
    SAME <- abs(apply(errors, c(1,3,4,5), mean)) / sameScale

    fmt <- function(x, digits=3) formatC(x, format="f", digits=digits)
    summaryTable <- function(M){
        # M: series x methods
        relGeo <- exp(colMeans(log(M / M[, "IC Selection"])))
        ranks <- t(apply(M, 1, rank))
        tab <- cbind(t(apply(M, 2, quantile, probs=c(0.25, 0.5))), mean=colMeans(M),
                     Q3=apply(M, 2, quantile, 0.75), avgRank=colMeans(ranks),
                     relGeoMean=relGeo, winVsICSel=colMeans(M < M[, "IC Selection"]))
        apply(tab, 2, fmt)
    }
    for(ex in experimentNames){
        for(metric in c("RMSSE", "SAME")){
            M <- get(metric)[,,ex,"0.05"]
            out <- c(out, paste0("--- ", ex, " / ", metric, " (alpha=0.05)"),
                     capture.output(print(noquote(summaryTable(M)))))
        }
        test <- rmcb(RMSSE[,,ex,"0.05"], outplot="none")
        groups <- apply(test$groups, 2, function(g) paste(rownames(test$groups)[g], collapse=", "))
        out <- c(out, paste0("Nemenyi RMSSE mean ranks: ",
                             paste(names(test$mean), fmt(test$mean, 2), sep="=", collapse="; ")),
                 paste0("Not significantly different from best: ", groups[1]))
        if(plots){
            pdf(figurePath(paste0("revision-", d, "-Nemenyi-", ex, ".pdf")), width=3, height=8)
            par(mar=c(8,4,1,1))
            plot(test, main="", outplot="mcb", ylab="Mean rank")
            dev.off()
        }
        # Pool sizes and alpha sensitivity
        poolSizes <- sapply(alphas, function(a) mean(sapply(results, function(r) length(r$pools[[ex]][[as.character(a)]]))))
        sens <- sapply(as.character(alphas), function(a) colMeans(RMSSE[, c("Pool Mean", "Pool Median", "Pool IC Weights"), ex, a]))
        out <- c(out, paste0("Alpha sensitivity (", ex, "): mean pool size ",
                             paste(alphas, fmt(poolSizes, 1), sep="=", collapse="; ")),
                 capture.output(print(noquote(apply(sens, 2, fmt)))))
    }
    # Pool composition across families (alpha=0.05)
    for(ex in c("Cross", "CrossRel")){
        comp <- t(sapply(results, function(r){
            pool <- r$pools[[ex]][["0.05"]]
            table(factor(r$family[pool], levels=c("ETS", "ARIMA", "CES", "Theta")))
        }))
        out <- c(out, paste0("Pool composition ", ex, " (mean count; share of series with >=1): ",
                             paste(colnames(comp), fmt(colMeans(comp), 2), fmt(colMeans(comp > 0), 2),
                                   sep=" ", collapse="; ")))
    }
    # Capacity planning: one-step empirical quantiles of in-sample combined residuals
    madScale <- sameScale
    for(ex in experimentNames){
        cap <- array(NA, c(nSeries, length(methodsNames), length(serviceLevels), 3),
                     dimnames=list(NULL, methodsNames, serviceLevels, c("SL", "LostSales", "Unsold")))
        for(i in seq_len(nSeries)){
            res <- results[[i]]$combinedResiduals[,,ex]
            q <- apply(res, 2, quantile, probs=serviceLevels, na.rm=TRUE)
            capacity <- t(sweep(q, 2, results[[i]]$mean[1,,ex,"0.05"], "+"))
            a <- holdout[[i]][1]
            cap[i,,,1] <- a <= capacity
            cap[i,,,2] <- pmax(0, a - capacity) / madScale[i]
            cap[i,,,3] <- pmax(0, capacity - a) / madScale[i]
        }
        m <- apply(cap, c(2,3,4), mean)
        se <- apply(cap, c(2,3,4), sd) / sqrt(nSeries)
        tab <- do.call(cbind, lapply(dimnames(cap)[[4]], function(k)
            sapply(as.character(serviceLevels), function(s) paste0(fmt(m[,s,k]), " (", fmt(se[,s,k]), ")"))))
        colnames(tab) <- paste(rep(dimnames(cap)[[4]], each=3), serviceLevels)
        rownames(tab) <- methodsNames
        out <- c(out, paste0("--- Capacity ", ex, ": mean (s.e.) over series"),
                 capture.output(print(noquote(tab))))
    }
    if(!is.null(results[[1]]$longRunFactor)){
        lrf <- sapply(results, "[[", "longRunFactor")
        out <- c(out, "Long-run variance factor f of rank series (T_eff = T/f): quartiles by experiment",
                 capture.output(print(round(apply(lrf, 1, quantile, c(0.25, 0.5, 0.75)), 2))))
    }
    writeLines(out, resultsPath(paste0("summary-", d, ".txt")))
    save(RMSSE, SAME, file=resultsPath(paste0("metrics-", d, ".Rdata")))
    invisible(out)
}
