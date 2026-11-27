#### experiments/09-tables-figures/02-nemenyi-figure.R -- Figure 4 (fig:NemenyiMain) as one readable three-panel figure ####
# What:    Nemenyi (MCB) test on the RMSSE of the seven methods, alpha = 0.05 pools, Eurostat,
#          for the ETS, ARIMA and cross-family experiments, side by side in one PDF that is
#          included at full text width without rotation. Replaces the three separate
#          results/figures/revision-Nemenyi-<experiment>.pdf of experiments/09-tables-figures/01-tables-figures.R.
# Inputs:  results/01-accuracy/metrics-eurostat.Rdata (from experiments/01-accuracy/02-metrics.R)
# Outputs: results/figures/revision-Nemenyi.pdf (and a PNG preview in results/figures/revision-Nemenyi.png)
# Usage:   Rscript experiments/09-tables-figures/02-nemenyi-figure.R   (from the repository root)
source("R/paths.R")
suppressMessages(library(greybox))

e <- new.env()
load(resultsPath("metrics-eurostat.Rdata"), envir=e)
titles <- c(ETS="ETS", ARIMA="ARIMA", Cross="Across families")

drawPanels <- function(){
    par(mfrow=c(1,3), mar=c(8.5,4,2,0.5), mgp=c(2.4,0.8,0), cex=1, cex.axis=1, cex.lab=1.1)
    for(ex in names(titles)){
        test <- rmcb(e$RMSSE[,,ex,"0.05"], outplot="none")
        plot(test, outplot="mcb", main=titles[ex], ylab="Mean rank")
    }
}

pdf(figurePath("revision-Nemenyi.pdf"), width=10, height=4.5)
drawPanels()
invisible(dev.off())
png(figurePath("revision-Nemenyi.png"), width=10, height=4.5, units="in", res=110)
drawPanels()
invisible(dev.off())
