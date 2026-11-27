#### experiments/09-tables-figures/01-tables-figures.R -- LaTeX tables and figures of the paper ####
# What:    Writes the accuracy tables of Section 5 of the revised paper (and a few tables used only
#          in the response to the reviewers) and prints summaries quoted in the text and in the
#          response. The capacity-planning table and figure are written by
#          experiments/06-capacity-planning/capacity-planning.R, the three-panel Nemenyi figure by
#          02-nemenyi-figure.R.
# Inputs:  results/01-accuracy/{metrics,results}-<dataset>[-hac].Rdata (experiments/01-accuracy),
#          results/03-dependence-corrections/{metrics,results}-<dataset>-sk.Rdata (when MAIN_CORRECTION=sk),
#          results/02-theory-check/theoryCheck-<dataset>.Rdata (experiments/02-theory-check),
#          data/eurostatDataZoo.Rdata (country of each series, for clustered CIs)
# Outputs: results/tables/revision-main-RMSSE.tex  (tab:mainRMSSE)  results/tables/revision-main-SAME.tex (tab:mainSAME)
#          results/tables/revision-robust.tex      (tab:robust)     results/tables/revision-tourism.tex   (response letter, R1.M7)
#          results/tables/revision-alpha.tex       (not in the paper; superseded by fig:alphaPath)
#          results/tables/revision-theory.tex      (response letter, R1.M1)
#          results/figures/revision-Nemenyi-{ETS,ARIMA,Cross}.pdf (single panels; the paper uses
#          results/figures/revision-Nemenyi.pdf of 02-nemenyi-figure.R)
# Usage:   Rscript experiments/09-tables-figures/01-tables-figures.R   (from the repository root)
#          MAIN_CORRECTION=none|hac|sk selects the pooling test of the main results (default none:
#          plain Nemenyi test); the robustness and tourism tables show the other two as alternatives.
source("R/paths.R")
suppressMessages(library(greybox))
source("R/pooling-functions.R")
source("R/table-functions.R")
writeAccuracyTable <- function(d, metric, file, caption, label, clusters=NULL){
    e <- loadMetrics(d)
    lines <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               "\\renewcommand{\\arraystretch}{0.85}", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{lrrrrrcr}", "\\toprule",
               " & Q1 & Median & Mean & Q3 & Avg rank & Rel. geo. mean [95\\% CI] & Win \\% \\\\",
               "\\midrule")
    for(ex in experiments){
        a <- accuracyTable(e[[metric]][,,ex,"0.05"], clusters)
        cols <- list(boldBest(a$Q1), boldBest(a$Median), boldBest(a$Mean), boldBest(a$Q3),
                     boldBest(a$Rank, 2),
                     paste0(boldBest(a$Rel), " [", fmt(a$RelLow), ", ", fmt(a$RelHigh), "]"),
                     ifelse(names(a$Win)=="IC Selection", "--", boldBest(a$Win, 1, max)))
        cols <- lapply(cols, setNames, methodsNames)
        lines <- c(lines, paste0(" & \\multicolumn{7}{c}{", experimentLabels[ex], "} \\\\"),
                   "\\cmidrule{2-8}")
        for(m in methodsNames){
            lines <- c(lines, paste0(m, " & ", paste(sapply(cols, function(x) x[m]), collapse=" & "), " \\\\"))
        }
        if(ex!=tail(experiments, 1)) lines <- c(lines, "\\midrule")
    }
    lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
    writeLines(lines, file)
}

#### Robustness table: mean RMSSE (average rank) for several datasets / pooling variants ####
writeRobustTable <- function(datasets, file, caption, label){
    lines <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               "\\renewcommand{\\arraystretch}{0.85}", "\\begin{tabular}{lccc}", "\\toprule",
               " & ETS family & ARIMA family & Across families \\\\", "\\midrule")
    for(i in seq_along(datasets)){
        e <- loadMetrics(datasets[i])
        cells <- sapply(experiments, function(ex){
            M <- e$RMSSE[,,ex,"0.05"]
            boldBest(colMeans(M))
        })
        rownames(cells) <- methodsNames
        lines <- c(lines, paste0(" & \\multicolumn{3}{c}{", names(datasets)[i], "} \\\\"), "\\cmidrule{2-4}",
                   paste0(methodsNames, " & ", apply(cells, 1, paste, collapse=" & "), " \\\\"))
        if(i < length(datasets)) lines <- c(lines, "\\midrule")
    }
    lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
    writeLines(lines, file)
}

#### Significance level table: pool size and mean RMSSE of the pooled methods ####
writeAlphaTable <- function(d, file, caption, label){
    e <- loadMetrics(d)
    load(resultsPath(paste0("results-", d, ".Rdata")))
    lines <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               "\\renewcommand{\\arraystretch}{0.85}", "\\begin{tabular}{lrrrr}", "\\toprule",
               paste0(" & ", paste(paste0("$\\alpha=", alphas, "$"), collapse=" & "), " \\\\"), "\\midrule")
    for(ex in experiments){
        poolSizes <- sapply(alphas, function(a) mean(sapply(results, function(r) length(r$pools[[ex]][[as.character(a)]]))))
        lines <- c(lines, paste0(" & \\multicolumn{4}{c}{", experimentLabels[ex], "} \\\\"), "\\cmidrule{2-5}",
                   paste0("Average pool size & ", paste(fmt(poolSizes, 1), collapse=" & "), " \\\\"))
        for(m in c("Pool Mean", "Pool Median", "Pool IC Weights")){
            lines <- c(lines, paste0(m, " & ", paste(fmt(colMeans(e$RMSSE[, m, ex, ])), collapse=" & "), " \\\\"))
        }
        if(ex!=tail(experiments, 1)) lines <- c(lines, "\\midrule")
    }
    lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
    writeLines(lines, file)
}

#### Theory-to-data table (equal weights operator) ####
# Kappa of two logical vectors
kappa <- function(pred, act){
    po <- mean(pred==act)
    pe <- mean(pred)*mean(act) + mean(!pred)*mean(!act)
    if(pe==1) return(NA_real_)
    (po-pe)/(1-pe)
}
# AUC of score for the positive class (Mann-Whitney)
auc <- function(score, positive){
    n1 <- sum(positive); n0 <- sum(!positive)
    if(n1==0 || n0==0) return(NA_real_)
    (sum(rank(score)[positive]) - n1*(n1+1)/2)/(n1*n0)
}
theorySummary <- function(d){
    load(resultsPath(paste0("theoryCheck-", d, suffix, ".Rdata")))
    out <- NULL
    for(ex in experiments){
        x <- check[check$experiment==ex & check$operator=="Mean",]
        w <- check[check$experiment==ex & check$operator=="ICWeights",]
        win <- x$DOut > 0
        out <- rbind(out, data.frame(experiment=ex, n=nrow(x), Omega=median(x$Omega), r=median(x$rIn),
                                     rho=median(x$rhoIn), actual=mean(win)*100,
                                     predicted=mean(x$DIn>0)*100,
                                     kappa=kappa(x$DIn>0, win), auc=auc(x$DIn, win),
                                     spearman=cor(x$DIn, x$DOut, method="spearman"),
                                     icwExcluded=median(1-w$Omega), icwN=nrow(w)))
    }
    out
}
fmtU <- function(x, digits) ifelse(is.na(x), "--", fmt(x, digits))
writeTheoryTable <- function(datasets, file, caption, label){
    lines <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               "\\renewcommand{\\arraystretch}{0.85}", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{lrrrrrrrr}", "\\toprule",
               paste0(" & $\\Omega$ & $r$ & $\\rho$ & Pool wins \\% & Predicted \\% & $\\kappa$ & AUC & ",
                      "Spearman \\\\"), "\\midrule")
    for(i in seq_along(datasets)){
        s <- theorySummary(datasets[i])
        lines <- c(lines, paste0(" & \\multicolumn{8}{c}{", names(datasets)[i], "} \\\\"), "\\cmidrule{2-9}",
                   paste0(experimentLabels[s$experiment], " & ", fmt(s$Omega, 2), " & ", fmt(s$r, 1), " & ",
                          fmt(s$rho, 2), " & ", fmt(s$actual, 0), " & ", fmt(s$predicted, 0), " & ",
                          fmtU(s$kappa, 2), " & ", fmtU(s$auc, 2), " & ", fmt(s$spearman, 2), " \\\\"))
        if(i < length(datasets)) lines <- c(lines, "\\midrule")
    }
    lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
    writeLines(lines, file)
}

#### Nemenyi plots of RMSSE across series (main results) ####
plotNemenyi <- function(d, ex, file){
    e <- loadMetrics(d)
    test <- rmcb(e$RMSSE[,,ex,"0.05"], outplot="none")
    pdf(file, width=3, height=8)
    par(mar=c(8,4,1,1))
    plot(test, main="", outplot="mcb", ylab="Mean rank")
    dev.off()
}

#### Produce everything ####
mainCorrection <- Sys.getenv("MAIN_CORRECTION", "none")
suffixes <- c(none="", hac="-hac", sk="-sk")
stopifnot(mainCorrection %in% names(suffixes))
suffix <- suffixes[mainCorrection]
correctionLabels <- c(none="plain Nemenyi test", hac="HAC-corrected Nemenyi test",
                      sk="sk-corrected Nemenyi test")
alternatives <- setdiff(names(suffixes), c(mainCorrection, "sk"))
main <- paste0("eurostat", suffix)
load(dataPath("eurostatDataZoo.Rdata"))
countries <- eurostatMapping$geo
writeAccuracyTable(main, "RMSSE", tablePath("revision-main-RMSSE.tex"),
                   "RMSSE across the 357 Eurostat series.",
                   "tab:mainRMSSE", clusters=countries)
writeAccuracyTable(main, "SAME", tablePath("revision-main-SAME.tex"),
                   "SAME across the 357 Eurostat series. Columns as in Table~\\ref{tab:mainRMSSE}.",
                   "tab:mainSAME", clusters=countries)
writeRobustTable(c(setNames(paste0("eurostat", suffixes[alternatives]),
                            paste0("Eurostat, ", correctionLabels[alternatives])),
                   "Eurostat, pre-COVID (2012--2019)"=paste0("eurostatPreCOVID", suffix)),
                 tablePath("revision-robust.tex"),
                 "Robustness checks: mean RMSSE across the 357 Eurostat series.",
                 "tab:robust")
writeRobustTable(setNames(paste0("tourism", suffixes[c(mainCorrection, alternatives)]),
                          paste0("Tourism competition, monthly, $h=24$ (",
                                 correctionLabels[c(mainCorrection, alternatives)], ")")),
                 tablePath("revision-tourism.tex"),
                 "Tourism competition data (305 monthly series): mean RMSSE (average rank in parentheses).",
                 "tab:tourism")
writeAlphaTable(main, tablePath("revision-alpha.tex"),
                "Sensitivity to the significance level $\\alpha$ of the pooling test (Eurostat): average pool size and mean RMSSE of the pooled combinations.",
                "tab:alpha")
writeTheoryTable(c("Eurostat"="eurostat", "Eurostat, pre-COVID window"="eurostatPreCOVID"),
                 tablePath("revision-theory.tex"),
                 "In-sample sign of \\eqref{eq:mseDiff} and hold-out gains of Pool Mean over Mean.",
                 "tab:theory")
for(ex in experiments){
    plotNemenyi(main, ex, figurePath(paste0("revision-Nemenyi-", ex, ".pdf")))
}
#### Console summaries quoted in the text and in the response to the reviewers ####
# Theory summary for the text and the responses
for(d in c("eurostat", "eurostatPreCOVID", "tourism")){
    cat("==== ", d, "\n", sep="")
    print(theorySummary(d), digits=3)
}

# IC Weights versus IC Selection: share of series with forecasts within 1% at every horizon
for(d in paste0(c("eurostat", "eurostatPreCOVID", "tourism"), suffix)){
    load(resultsPath(paste0("results-", d, ".Rdata")))
    close <- sapply(experiments, function(ex) mean(sapply(results, function(r)
        max(abs(r$mean[, "IC Weights", ex, "0.05"] / r$mean[, "IC Selection", ex, "0.05"] - 1)) < 0.01)))
    cat(d, "ICW within 1% of ICS:", round(close*100), "\n")
}
load(resultsPath(paste0("theoryCheck-eurostat", suffix, ".Rdata")))
print(table(check$experiment, check$operator))
