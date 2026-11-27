#### experiments/07-simulation/02-supplement-tables.R -- LaTeX tables of the Supplementary Material (simulation study) ####
# What:    Writes the tables of the Supplementary Material from the saved simulation results and
#          prints the ranges quoted in the paper and in the response to the reviewers.
#          S1: size of the pooling test (experiments/07-simulation/01-simulation.R Part A generator, experiments/03-dependence-corrections/03-hac-bandwidth.R
#              estimators): standard test, Newey--West (Bartlett, fixed bandwidth, as
#              greybox::rmcb(correction="hac")) and AR(1) x seasonal AR(1) correction ("sk").
#          S2: pooling with known data generating processes (experiments/07-simulation/01-simulation.R Part B), standard
#              test (correction "none"), as in the main results of the paper.
# Inputs:  results/03-dependence-corrections/hac-bandwidth-size.Rdata
#          (experiments/03-dependence-corrections/03-hac-bandwidth.R size),
#          results/07-simulation/simulation-pooling.Rdata (01-simulation.R)
# Outputs: results/tables/supplement-size.tex     (tab:S-size)
#          results/tables/supplement-pools.tex    (tab:S-pools)
#          results/tables/supplement-accuracy.tex (tab:S-accuracy)
#          results/tables/supplement-regret.tex   (tab:S-regret)
#          results/tables/supplement-theory.tex   (tab:S-theory)
# Usage:   Rscript experiments/07-simulation/02-supplement-tables.R   (from the repository root)
source("R/paths.R")
fmt <- function(x, digits=3) ifelse(is.na(x), "--", formatC(x, format="f", digits=digits))
# resize=TRUE scales the tabular to the text width
writeTable <- function(file, caption, label, colSpec, header, body, size="\\footnotesize", resize=FALSE){
    writeLines(c("\\begin{table}[!htbp]", size, "\\centering",
                 paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
                 "\\setlength{\\tabcolsep}{3.5pt}", if(resize) "\\resizebox{\\textwidth}{!}{%",
                 paste0("\\begin{tabular}{", colSpec, "}"), "\\toprule",
                 header, "\\midrule", body, "\\bottomrule", "\\end{tabular}", if(resize) "}",
                 "\\end{table}"), file)
}
# Kappa of two logical vectors and AUC (Mann-Whitney), as in experiments/09-tables-figures/01-tables-figures.R
kappa <- function(pred, act){
    po <- mean(pred==act)
    pe <- mean(pred)*mean(act) + mean(!pred)*mean(!act)
    if(pe==1) return(NA_real_)
    (po-pe)/(1-pe)
}
auc <- function(score, positive){
    n1 <- sum(positive); n0 <- sum(!positive)
    if(n1==0 || n0==0) return(NA_real_)
    (sum(rank(score)[positive]) - n1*(n1+1)/2)/(n1*n0)
}

#### S1: size ####
load(resultsPath("hac-bandwidth-size.Rdata"))
nullLabels <- c("AR(1), $\\rho=0$", "AR(1), $\\rho=0.3$", "AR(1), $\\rho=0.6$", "AR(1), $\\rho=0.9$",
                "MA(1), $\\theta=0.5$", "AR(2), $(1, -0.5)$", "AR(1) $t_3$, $\\rho=0.6$",
                "SAR(1)$_{12}$, $\\Phi=0.4$", "AR(1)$\\times$SAR(1)$_{12}$")
rejAR <- tablesAR$reject
rejAR$null <- nullLabels[match(rejAR$rho, c(0, 0.3, 0.6, 0.9))]
rejO <- tablesOther$reject
rejO$null <- nullLabels[5:9][match(rejO$dgp, c("ma1", "ar2", "t3", "sar", "ar1sar"))]
rej <- rbind(rejAR[, c("null", "p", "obs", "plain", "a", "sk")], rejO[, c("null", "p", "obs", "plain", "a", "sk")])
body <- NULL
for(nl in nullLabels){
    for(p in c(5, 15)){
        x <- rej[rej$null==nl & rej$p==p,]
        x <- x[order(x$obs),]
        body <- c(body, paste0(if(p==5) nl else "", " & ", p, " & ",
                               paste(fmt(100*c(x$plain, x$a, x$sk), 1), collapse=" & "), " \\\\"))
    }
}
writeTable(tablePath("supplement-size.tex"),
           paste0("Empirical size of the pooling test: percentage of 2000 replications in which at least one ",
                  "of $p$ equally good models is excluded from the pool, nominal level 5\\%. Columns: number ",
                  "of observations $T$."),
           "tab:S-size", "llrrrrrrrrr",
           c(" & & \\multicolumn{3}{c}{Standard test} & \\multicolumn{3}{c}{Newey--West} & \\multicolumn{3}{c}{AR $\\times$ seasonal AR} \\\\",
             "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
             "Scores & $p$ & 48 & 96 & 160 & 48 & 96 & 160 & 48 & 96 & 160 \\\\"),
           body)
cat("S1 size (%), standard test by null:\n")
print(aggregate(cbind(plain=100*plain, hac=100*a, sk=100*sk) ~ null, data=rej, FUN=function(z) round(range(z), 1)))

#### S2: known DGPs ####
load(resultsPath("simulation-pooling.Rdata"))
mainCorrection <- "none"
scenarioLabels <- c(ANA="ETS(A,N,A)", AAdA="ETS(A,Ad,A)", MAM="ETS(M,A,M)", `MAM-out`="ETS(M,A,M), out",
                    airline="ARIMA(0,1,1)(0,1,1)$_{12}$")
cellOrder <- function(x){
    x <- x[x$correction==mainCorrection,]
    x[order(match(x$scenario, names(scenarioLabels)), x$obs, x$extra),]
}
rowLabel <- function(x, i){
    first <- i==1 || x$scenario[i]!=x$scenario[i-1]
    firstT <- first || x$obs[i]!=x$obs[i-1]
    paste0(if(first) scenarioLabels[x$scenario[i]] else "", " & ", if(firstT) x$obs[i] else "", " & ", x$extra[i])
}
ruleBetween <- function(x, i) if(i < nrow(x) && x$scenario[i]!=x$scenario[i+1]) "\\midrule" else NULL

# Pools
pt <- cellOrder(poolTable)
body <- NULL
for(i in seq_len(nrow(pt))){
    body <- c(body, paste0(rowLabel(pt, i), " & ", pt$p[i], " & ", fmt(pt$poolSize[i], 2), " & ",
                           fmt(100*pt$oracleIn[i], 1), " & ", fmt(100*pt$eloOracleIn[i], 1), " & ",
                           fmt(100*pt$falseInclusion[i], 1), " & ", fmt(100*pt$falseExclusion[i], 1), " & ",
                           fmt(100*pt$poorInclusion[i], 1), " & ", fmt(pt$jaccard[i], 2), " \\\\"),
              ruleBetween(pt, i))
}
writeTable(tablePath("supplement-pools.tex"),
           paste0("Pools formed by the standard test at the 5\\% level: average pool size, percentage of series ",
                  "in which the generating model and the expected-loss oracle are in the pool, percentage of ",
                  "irrelevant models included, of relevant models excluded, and of the added unsuitable models ",
                  "included, and the Jaccard index between the pools of two independent series from the same ",
                  "process. 1000 replications per row."),
           "tab:S-pools", "lrrrrrrrrrr",
           paste0("Process & $T$ & Added & $p$ & Pool size & Generating \\% & Oracle \\% & False incl. \\% & ",
                  "False excl. \\% & Unsuitable \\% & Jaccard \\\\"),
           body, resize=TRUE)

# Accuracy: geometric mean RMSSE relative to IC Selection with 95% CI
accMethods <- c("IC Weights", "Mean", "Median", "Pool Mean", "Pool Median")
at <- accuracyTable[accuracyTable$correction==mainCorrection,]
body <- NULL
for(i in seq_len(nrow(pt))){
    x <- at[at$scenario==pt$scenario[i] & at$obs==pt$obs[i] & at$extra==pt$extra[i],]
    x <- x[match(accMethods, x$method),]
    best <- min(c(1, x$relGeo))
    cellText <- paste0(fmt(x$relGeo), " {\\tiny[", fmt(x$relGeoLo), ", ", fmt(x$relGeoHi), "]}")
    isBest <- fmt(x$relGeo)==fmt(best)
    cellText[isBest] <- paste0("\\textbf{", fmt(x$relGeo[isBest]), "} {\\tiny[", fmt(x$relGeoLo[isBest]), ", ",
                               fmt(x$relGeoHi[isBest]), "]}")
    body <- c(body, paste0(rowLabel(pt, i), " & ", paste(cellText, collapse=" & "), " \\\\"), ruleBetween(pt, i))
}
writeTable(tablePath("supplement-accuracy.tex"),
           paste0("Geometric mean of RMSSE relative to IC Selection, with 95\\% confidence interval, pools formed ",
                  "by the standard test. Values below one favour the method; the best value in each row is in ",
                  "bold. Pool IC Weights coincides with IC Weights to three decimals in every row and is omitted."),
           "tab:S-accuracy", "lrrrrrrr",
           paste0("Process & $T$ & Added & ", paste(accMethods, collapse=" & "), " \\\\"),
           body, size="\\scriptsize", resize=TRUE)

# Regret over the best top-k-by-AICc mean
regMethods <- c("IC Selection", "IC Weights", "Mean", "Median", "Pool Mean", "Pool Median")
rt <- regretTable[regretTable$correction==mainCorrection,]
body <- NULL
for(i in seq_len(nrow(pt))){
    x <- rt[rt$scenario==pt$scenario[i] & rt$obs==pt$obs[i] & rt$extra==pt$extra[i],]
    x <- x[match(regMethods, x$method),]
    cellText <- fmt(x$regret)
    isBest <- cellText==fmt(min(x$regret))
    cellText[isBest] <- paste0("\\textbf{", cellText[isBest], "}")
    body <- c(body, paste0(rowLabel(pt, i), " & ", paste(cellText, collapse=" & "), " \\\\"), ruleBetween(pt, i))
}
writeTable(tablePath("supplement-regret.tex"),
           paste0("Mean regret: RMSSE of the method minus that of the best feasible subset, the most accurate ",
                  "mean of the $k$ models with the lowest AICc, $k=1,\\ldots,p$, chosen on the hold-out. ",
                  "Lowest value in each row in bold."),
           "tab:S-regret", "lrrrrrrrr",
           paste0("Process & $T$ & Added & ", paste(regMethods, collapse=" & "), " \\\\"),
           body)

# Theory check (equal weights), as Table 5 of the paper
ps <- perSeries[perSeries$correction==mainCorrection & is.finite(perSeries$DIn) & is.finite(perSeries$DOut),]
theory <- do.call(rbind, lapply(seq_len(nrow(pt)), function(i){
    x <- ps[ps$scenario==pt$scenario[i] & ps$obs==pt$obs[i] & ps$extra==pt$extra[i],]
    win <- x$DOut > 0
    data.frame(scenario=pt$scenario[i], obs=pt$obs[i], extra=pt$extra[i], n=nrow(x),
               Omega=median(x$OmegaIn), r=median(x$rIn), rho=median(x$rhoIn), actual=100*mean(win),
               expected=100*mean(x$DExp > 0), predicted=100*mean(x$DIn > 0), losses=sum(!win),
               lossesPredicted=sum(!win & x$DIn <= 0), kappa=kappa(x$DIn > 0, win), auc=auc(x$DIn, win),
               spearman=cor(x$DIn, x$DOut, method="spearman"))
}))
body <- NULL
for(i in seq_len(nrow(theory))){
    s <- theory[i,]
    body <- c(body, paste0(rowLabel(pt, i), " & ", fmt(s$Omega, 2), " & ", fmt(s$r, 1), " & ", fmt(s$rho, 2), " & ",
                           fmt(s$actual, 0), " & ", fmt(s$expected, 0), " & ", fmt(s$predicted, 0), " & ",
                           s$losses, " & ", s$lossesPredicted, " & ", fmt(s$kappa, 2), " & ", fmt(s$auc, 2), " & ",
                           fmt(s$spearman, 2), " \\\\"), ruleBetween(pt, i))
}
writeTable(tablePath("supplement-theory.tex"),
           paste0("Condition~(4) of the paper on the simulated series, equal-weights operator, pools formed by ",
                  "the standard test: in-sample medians of $\\Omega$, $r$ and $\\rho$; percentage of series in ",
                  "which Pool Mean is more accurate than Mean on the hold-out and in expected loss, and in which ",
                  "the in-sample condition predicts it; number of hold-out losses and of those predicted; ",
                  "$\\kappa$ of the predicted and the realised signs; AUC of the in-sample difference for wins ",
                  "against losses; rank correlation of the in-sample and hold-out differences."),
           "tab:S-theory", "lrrrrrrrrrrrrr",
           paste0("Process & $T$ & Added & $\\Omega$ & $r$ & $\\rho$ & Wins \\% & Expected \\% & Predicted \\% & ",
                  "Losses & Predicted & $\\kappa$ & AUC & Spearman \\\\"),
           body, size="\\scriptsize", resize=TRUE)

#### Ranges quoted in the text ####
inside <- pt$scenario %in% c("ANA", "AAdA", "MAM")
rng <- function(x, d=3) paste(fmt(range(x, na.rm=TRUE), d), collapse=" -- ")
cat("\nS2 (standard test)\n")
cat("pool size:", rng(pt$poolSize, 2), "; ETS-only cells (added 0):", rng(pt$poolSize[pt$extra==0], 2), "\n")
cat("generating model retained (inside):", rng(pt$oracleIn[inside]), "\n")
cat("expected-loss oracle retained:", rng(pt$eloOracleIn), "\n")
cat("false inclusion:", rng(pt$falseInclusion[inside]), "; false exclusion:", rng(pt$falseExclusion[inside]), "\n")
cat("unsuitable included, T=60:", rng(pt$poorInclusion[pt$obs==60]), "; T=160:", rng(pt$poorInclusion[pt$obs==160]), "\n")
cat("Jaccard inside:", rng(pt$jaccard[inside], 2), "; outside:", rng(pt$jaccard[!inside], 2), "\n")
cat("Pool Mean beats Mean (% series):", rng(theory$actual, 1), "\n")
pm <- at[at$method=="Pool Mean",]
pm <- pm[order(match(pm$scenario, names(scenarioLabels)), pm$obs, pm$extra),]
print(data.frame(pm[, c("scenario", "obs", "extra")], poolMean=round(pm$relGeo, 3),
                 poolMedian=round(at$relGeo[at$method=="Pool Median"][match(paste(pm$scenario, pm$obs, pm$extra),
                     with(at[at$method=="Pool Median",], paste(scenario, obs, extra)))], 3),
                 icw=round(at$relGeo[at$method=="IC Weights"][match(paste(pm$scenario, pm$obs, pm$extra),
                     with(at[at$method=="IC Weights",], paste(scenario, obs, extra)))], 3)))
cat("IC Weights relative to IC Selection:", rng(at$relGeo[at$method=="IC Weights"]), "\n")
bestRegret <- do.call(rbind, lapply(split(rt, paste(rt$scenario, rt$obs, rt$extra)), function(x)
    data.frame(x[1, c("scenario", "obs", "extra")], best=paste(x$method[x$regret <= min(x$regret) + 1e-3], collapse="/"))))
print(bestRegret[bestRegret$extra==0,])
cat("theory: predicted", rng(theory$predicted, 1), "; kappa", rng(theory$kappa, 2), "; AUC", rng(theory$auc, 2),
    "; Spearman", rng(theory$spearman, 2), "; predicted losses", sum(theory$lossesPredicted), "of", sum(theory$losses), "\n")
# Number of base (ETS) models in the pool: pool size minus the added unsuitable models included
etsIn <- pt$poolSize - ifelse(is.na(pt$poorInclusion), 0, pt$poorInclusion*pt$extra)
for(o in c(60, 160)){
    x0 <- etsIn[pt$obs==o & pt$extra==0]; x15 <- etsIn[pt$obs==o & pt$extra==15]
    cat("increase of ETS models in the pool with 15 added models, T =", o, ":", rng(x15 - x0, 2), "\n")
}
