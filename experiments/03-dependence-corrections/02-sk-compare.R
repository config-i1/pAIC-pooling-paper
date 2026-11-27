#### experiments/03-dependence-corrections/02-sk-compare.R -- compare the sk, hac and plain (none) pooling corrections ####
# What:    For each dataset and experiment (ETS, ARIMA, Cross) at alpha = .05: mean pool size, and
#          for the seven methods mean RMSSE, average rank, relative geometric mean vs IC Selection
#          (95% CI clustered by country for Eurostat, iid for tourism; accuracyTable() of
#          experiments/09-tables-figures/01-tables-figures.R), mean SAME and its relative geometric mean, membership of the
#          best group of the Nemenyi test on RMSSE. Plus the alpha grid of the pooled methods (sk).
# Inputs:  results/01-accuracy/{results,metrics}-<dataset>[-hac].Rdata,
#          results/03-dependence-corrections/{results,metrics}-<dataset>-sk.Rdata
# Outputs: results/03-dependence-corrections/sk-compare.txt, results/03-dependence-corrections/sk-compare.Rdata
# Usage:   Rscript experiments/03-dependence-corrections/02-sk-compare.R
source("R/paths.R")
suppressMessages(source("R/pooling-functions.R"))
source("R/table-functions.R")   # accuracyTable(), meanSE(), fmt(), loadMetrics()

load(dataPath("eurostatDataZoo.Rdata"))
countries <- eurostatMapping$geo
corrs <- c(none="", hac="-hac", sk="-sk")
short <- c("ICSel", "ICW", "Mean", "Median", "PMean", "PMed", "PICW")
out <- character(0)
tab <- NULL
alphaTab <- NULL
for(d in c("eurostat", "eurostatPreCOVID", "tourism")){
    for(cr in names(corrs)){
        e <- new.env()
        load(resultsPath(paste0("results-", d, corrs[cr], ".Rdata")), envir=e)
        m <- loadMetrics(paste0(d, corrs[cr]))
        ok <- sapply(e$results, function(r) is.null(r$error))
        stopifnot(all(ok))
        cl <- if(d=="tourism") NULL else countries
        for(ex in c("ETS", "ARIMA", "Cross")){
            pool <- sapply(alphas, function(a) mean(sapply(e$results, function(r) length(r$pools[[ex]][[as.character(a)]]))))
            f <- median(sapply(e$results, function(r) r$longRunFactor[ex]))
            aR <- accuracyTable(m$RMSSE[,,ex,"0.05"], cl)
            aS <- accuracyTable(m$SAME[,,ex,"0.05"], cl)
            best <- rmcb(m$RMSSE[,,ex,"0.05"], outplot="none")
            inBest <- methodsNames %in% rownames(best$groups)[best$groups[,1]]
            tab <- rbind(tab, data.frame(dataset=d, correction=cr, experiment=ex, method=methodsNames,
                                         poolSize=pool[alphas==0.05], f=f,
                                         RMSSE=aR$Mean, rank=aR$Rank, rel=aR$Rel, relLow=aR$RelLow,
                                         relHigh=aR$RelHigh, SAME=aS$Mean, relSAME=aS$Rel,
                                         bestGroup=inBest, row.names=NULL))
            if(cr=="sk"){
                for(a in seq_along(alphas)){
                    alphaTab <- rbind(alphaTab, data.frame(dataset=d, experiment=ex, alpha=alphas[a],
                        poolSize=pool[a], t(colMeans(m$RMSSE[, 5:7, ex, as.character(alphas[a])])),
                        check.names=FALSE))
                }
            }
        }
    }
}
save(tab, alphaTab, file=resultsPath("sk-compare.Rdata"))

fmt <- function(x, digits=3) formatC(x, format="f", digits=digits)
for(d in unique(tab$dataset)){
    for(ex in c("ETS", "ARIMA", "Cross")){
        s <- tab[tab$dataset==d & tab$experiment==ex, ]
        out <- c(out, paste0("### ", d, " / ", ex), "",
                 paste0("Pool size (alpha .05): ", paste(names(corrs), fmt(s$poolSize[s$method=="IC Selection"], 1), sep=" ", collapse=", "),
                        "; median f: ", paste(names(corrs), fmt(s$f[s$method=="IC Selection"], 2), sep=" ", collapse=", ")), "",
                 "| method | RMSSE none / hac / sk | rank none / hac / sk | rel. geo. mean [95% CI] none / hac / sk | SAME none / hac / sk | best group none / hac / sk |",
                 "|---|---|---|---|---|---|")
        for(i in seq_along(methodsNames)){
            r <- s[s$method==methodsNames[i], ]
            rel <- if(i==1) "1 / 1 / 1" else paste(paste0(fmt(r$rel), " [", fmt(r$relLow), ", ", fmt(r$relHigh), "]"), collapse=" / ")
            out <- c(out, paste0("| ", methodsNames[i], " | ", paste(fmt(r$RMSSE), collapse=" / "), " | ",
                                 paste(fmt(r$rank, 2), collapse=" / "), " | ", rel, " | ",
                                 paste(fmt(r$SAME), collapse=" / "), " | ",
                                 paste(ifelse(r$bestGroup, "Y", "-"), collapse=" / "), " |"))
        }
        out <- c(out, "")
    }
}
out <- c(out, "### Alpha grid, sk: mean pool size and mean RMSSE of the pooled methods", "",
         "| dataset | experiment | alpha | pool | Pool Mean | Pool Median | Pool IC Weights |", "|---|---|---|---|---|---|---|",
         apply(alphaTab, 1, function(r) paste0("| ", r[1], " | ", r[2], " | ", r[3], " | ", fmt(as.numeric(r[4]), 1), " | ",
                                               paste(fmt(as.numeric(r[5:7])), collapse=" | "), " |")))
writeLines(out, resultsPath("sk-compare.txt"))
