#### experiments/09-tables-figures/02-pool-sensitivity.R -- sensitivity of the pools to the test level ####
# For a whole dataset, the pools are formed at a grid of Nemenyi confidence levels, once from
# pAICc/qpAICc and once from the validation MSE. For each level it records the pool size per series
# and the RMSSE of the pooled forecasts, and plots, per family:
#   - shaded area : mean pool size, from the bottom axis to its value, right axis (levels 80%-99.9%)
#   - lines       : mean RMSSE of Pool Mean, Pool Median, Pool IC Weights (and Pool Val Weights)
#   - dashed      : the unpooled IC Weights (and Val Weights) for reference
# The validation MSEs are read from the stored validation run (no re-validation); the final fits
# are redone, which is fast. Results are cached in results/09-tables-figures/pool-sensitivity-<d>.Rdata.
# Usage (from the project root): Rscript experiments/09-tables-figures/02-pool-sensitivity.R [dataset]
#   Writes results/figures/validation-sens-<d>-{ic,validation}.pdf (SENS_PNG=1 adds .png)
#   SENS_VALFILE: optional path of the validation results to read (default: the dataset's results file)
#   SENS_REFIT=1 : recompute even if the cache exists
suppressMessages({source("R/pooling-functions.R")
                  library(doParallel)})
d <- commandArgs(trailingOnly=TRUE); if(length(d)==0) d <- "eurostat"
levels <- c(0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.975, 0.99, 0.995, 0.999)
alphas <- 1 - levels
cacheFile <- resultsPath(paste0("pool-sensitivity-", d, ".Rdata"))

if(!file.exists(cacheFile) || Sys.getenv("SENS_REFIT")=="1"){
  valFile <- Sys.getenv("SENS_VALFILE", resultsPath(paste0("results-", d, ".Rdata")))
  vr <- new.env(); load(valFile, vr)
  ds <- buildDatasets()[[d]]
  stopifnot(identical(names(vr$results), names(ds$series)))
  cl <- makeCluster(as.integer(Sys.getenv("NCORES", nCores())))
  registerDoParallel(cl)
  clusterCall(cl, setwd, getwd())
  invisible(clusterEvalQ(cl, suppressMessages(source("R/pooling-functions.R"))))
  t0 <- Sys.time()
  out <- foreach(y=ds$series, r=vr$results) %dopar% {
    tryCatch({
      # Reuse the stored validation MSEs instead of re-estimating at every origin
      assign("validationErrors", function(yIn, nOrigins, hVal) list(valMSE=r$valMSE, origins=r$valOrigins),
             envir=.GlobalEnv)
      runs <- list(ic=poolingExperiment(y, h=ds$h, alphas=alphas, method="ic"),
                   validation=poolingExperiment(y, h=ds$h, alphas=alphas, method="validation"))
      yIn <- head(as.numeric(y), length(y)-ds$h); yOut <- tail(as.numeric(y), ds$h)
      sc <- sqrt(mean(diff(yIn)^2))
      lapply(runs, function(x) list(
        rmsse=sqrt(apply((x$mean - yOut)^2, 2:4, mean)) / sc,          # methods x experiments x alphas
        size=sapply(x$pools, function(p) sapply(p, length)),          # alphas x experiments
        n=table(x$family)))
    }, error=function(e) list(error=conditionMessage(e)))
  }
  stopCluster(cl)
  err <- sapply(out, function(o) !is.null(o$error))
  cat(d, ": ", length(out), " series, errors: ", sum(err), ", time: ",
      round(as.numeric(Sys.time()-t0, units="mins"), 1), " min\n", sep="")
  out <- out[!err]
  sens <- lapply(c(ic="ic", validation="validation"), function(m) list(
    rmsse=simplify2array(lapply(out, function(o) o[[m]]$rmsse)),   # methods x exp x alphas x series
    size=simplify2array(lapply(out, function(o) o[[m]]$size))))    # alphas x exp x series
  save(sens, levels, alphas, file=cacheFile)
} else load(cacheFile)

## Plot: one figure per pool type, one panel per family
fams <- c(ETS="ETS", ARIMA="ARIMA", Cross="Across families")
# RColorBrewer Set1: red, blue, green, purple, orange, yellow, brown
set1 <- RColorBrewer::brewer.pal(9, "Set1")
cols <- c("Pool Mean"=set1[2], "Pool Median"=set1[1], "Pool IC Weights"=set1[3], "Pool Val Weights"=set1[4])
refCols <- c("IC Weights"=set1[5], "Val Weights"=set1[7])
ki <- which(levels >= 0.80)                  # plotted range: 80% to 99.9%
x <- seq_along(ki); lv <- levels[ki]
# PDF only; SENS_PNG=1 also writes PNG previews
for(dev in c("pdf", if(Sys.getenv("SENS_PNG")=="1") "png")) for(m in names(sens)){
  pm <- if(m=="ic") c("Pool Mean","Pool Median","Pool IC Weights") else names(cols)
  refs <- if(m=="ic") "IC Weights" else c("IC Weights","Val Weights")
  title <- if(m=="ic") "Pools from pAICc / qpAICc" else "Pools from validation MSE"
  fn <- figurePath(paste0("validation-sens-", d, "-", m, ".", dev))
  # Sized for a full-width figure (about 6.5in): text at 9pt drawn at 7.5in prints close to \footnotesize
  if(dev=="png") png(fn, width=7.5, height=2.8, units="in", res=200, pointsize=9) else pdf(fn, width=7.5, height=2.8, pointsize=9)
  par(mfrow=c(1,3)); par(cex=1, mar=c(2.1,3.9,1.4,2.7), oma=c(3.1,0,1.4,0), las=1, cex.axis=1, cex.lab=1, cex.main=1, font=1, font.axis=1, font.lab=1, font.main=1, mgp=c(1.9,0.5,0), tcl=-0.3)
  for(ex in names(fams)){
    R <- apply(sens[[m]]$rmsse[, ex, ki, , drop=FALSE], c(1,3), mean)[, , drop=TRUE]   # methods x levels
    sMean <- rowMeans(sens[[m]]$size[ki, ex, ])
    yl <- range(R[c(pm, refs), ]); yl <- yl + c(-1, 1)*0.08*diff(yl)
    # Pool-size axis need not start at 0; the area keeps to the lower part of the panel
    lo <- max(0, floor(min(sMean)) - 1); sl <- c(lo, lo + 2.2*(max(sMean) - lo))
    # Mean pool size: shaded area from the bottom axis to its value, right axis
    plot(NA, xlim=range(x), ylim=sl, axes=FALSE, xlab="", ylab="", yaxs="i")
    polygon(c(x[1], x, x[length(x)]), c(lo, sMean, lo), col=adjustcolor("grey60", 0.3), border="grey60")
    axis(4, mgp=c(3,0.35,0), tcl=-0.25)
    mtext("Mean pool size", side=4, line=1.4, las=0, cex=1)
    # Mean RMSSE as lines on the left axis
    par(new=TRUE)
    plot(NA, xlim=range(x), ylim=yl, xaxt="n", xlab="",
         ylab="", main=fams[ex], font.main=1)
    mtext("Mean RMSSE", side=2, line=2.6, las=0, cex=1)
    axis(1, at=x, labels=FALSE)   # labels via mtext so that none is dropped
    mtext(paste0(lv*100), side=1, at=x, line=ifelse(seq_along(x) %% 2 == 1, 0.25, 1.05), cex=1)  # staggered
    abline(v=x[lv==0.95], lty=3, col="grey50")
    for(r in refs) abline(h=mean(sens[[m]]$rmsse[r, ex, 1, ]), lty=2, lwd=1.6, col=refCols[r])
    for(p in pm) lines(x, R[p, ], col=cols[p], lwd=2, type="o", pch=19, cex=0.5)
    box()
  }
  mtext(paste0(title, " (", d, ", ", dim(sens[[m]]$size)[3], " series)"), outer=TRUE, line=0.2, cex=1)
  mtext("Confidence level of the Nemenyi test (%)", side=1, outer=TRUE, line=0.3, cex=1)
  par(fig=c(0,1,0,1), oma=c(0,0,0,0), mar=c(0,0,0,0), new=TRUE); plot.new()
  labs <- c(pm, refs, "Mean pool size")   # dashed = unpooled benchmarks, stated in the caption
  # One line; each entry as wide as its own text plus a small gap
  legend("bottom", horiz=TRUE, bty="n", cex=1, text.width=strwidth(labs) + 0.5*strwidth("m"),
         legend=labs,
         col=c(cols[pm], refCols[refs], adjustcolor("grey60", 0.5)), lty=c(rep(1, length(pm)), rep(2, length(refs)), NA),
         lwd=c(rep(2, length(pm)), rep(1.6, length(refs)), NA), pch=c(rep(19, length(pm)), rep(NA, length(refs)), 15),
         pt.cex=c(rep(0.8, length(pm)), rep(1, length(refs)), 2), x.intersp=0.4, seg.len=1.1)
  invisible(dev.off())
}
cat("figures written\n")
