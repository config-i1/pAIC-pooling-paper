#### experiments/04-significance-level/02-alpha-path-logit.R -- Figure 5 and the extended alpha path on a logit scale (Eurostat) ####
# What:    Pools and mean RMSSE of the pooled combinations over significance levels on the logit scale
#          x = log10(alpha/(1-alpha)): from 1e-160 (every candidate pooled, i.e. the simple combination)
#          to 1 - 1e-160 (a single model, i.e. selection). Computed from the recorded mean ranks and
#          forecasts of experiments/04-significance-level/01-alpha-path.R (no refit). Critical values: qtukey / tailTukey for small alpha
#          (as experiments/04-significance-level/01-alpha-path.R), and an inversion of the lower tail of the studentised range for alpha
#          close to 1, where qtukey is unreliable.
#          Figure 5 (fig:alphaPath): alpha from 1e-12 to 0.1, with the nominal 0.05 and the median levels
#          implied by the Newey-West (NW) and autoregressive (AR) corrections.
#          Extended figure: the whole range, the range of Figure 5 shaded.
# Inputs:  results/04-significance-level/alpha-grid-eurostat.Rdata, results/04-significance-level/alpha-equivalence.Rdata (from experiments/04-significance-level/01-alpha-path.R)
# Outputs: results/04-significance-level/alpha-path-logit.Rdata, results/figures/revision-alpha-path.pdf,
#          results/figures/revision-alpha-path-extended.pdf (fig:alphaPathFull)
# Usage:   Rscript experiments/04-significance-level/02-alpha-path-logit.R   (from the repository root; about 5 min, single core)
#          ALPHA_LOGIT_REFIT=0 redraws the figures from the saved alpha-path-logit.Rdata (seconds).
source("R/paths.R")
# log10 of P(range <= q) for the studentised range, df = Inf
log10Lower <- function(q, p){
  # P(range <= q) = p * int phi(z) [Phi(z) - Phi(z-q)]^(p-1) dz, on a fine grid in log space
  z <- seq(-10, 10 + q, by=0.0005)
  d <- if(q < 1e-4) log(q) + dnorm(z - q/2, log=TRUE) else
       ifelse(z < q/2, log(pmax(pnorm(z) - pnorm(z - q), 1e-320)),
              log(pmax(pnorm(z - q, lower.tail=FALSE) - pnorm(z, lower.tail=FALSE), 1e-320)))
  lf <- dnorm(z, log=TRUE) + (p-1)*d
  m <- max(lf)
  (log(p) + m + log(sum(exp(lf - m))*0.0005))/log(10)
}
qForUpper <- function(k, p) uniroot(function(q) log10Lower(q, p) + k, c(1e-12, qtukey(0.9, p, Inf)), tol=1e-14)$root
suppressMessages(source("R/pooling-functions.R"))
source("R/alpha-functions.R")   # critValue(), poolAt(), metricsOf()
experiments <- c("ETS", "ARIMA", "Cross")
# ALPHA_LOGIT_REFIT=0 reuses the saved results/04-significance-level/alpha-path-logit.Rdata (plots only)
logitFile <- resultsPath("alpha-path-logit.Rdata")
if(Sys.getenv("ALPHA_LOGIT_REFIT", "1")=="1" || !file.exists(logitFile)){
    critCache <- new.env()
    g <- new.env(); load(resultsPath("alpha-grid-eurostat.Rdata"), envir=g)
    P <- sapply(experiments, function(ex) length(g$recorded[[1]][[ex]]$means))
    # Levels as x = log10(alpha/(1-alpha)); left: alpha = 10^-k, right: alpha = 1 - 10^-k
    leftA <- c(0.25, 0.1, 0.05, 0.02, 0.01, 5e-3, 2e-3, 1e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-15, 1e-20, 1e-25, 1e-30, 1e-40, 10^-seq(50, 160, 10))
    rightK <- c(log10(2), log10(4), 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 120, 140, 160)
    L <- c(log10(leftA/(1-leftA)), log10(10^rightK - 1))     # right: alpha = 1 - 10^-k, logit = log10((1-10^-k)/10^-k)
    L[length(leftA) + which(rightK > 15)] <- rightK[rightK > 15]
    qTab <- sapply(experiments, function(ex) c(sapply(leftA, critValue, p=P[ex]), sapply(rightK, qForUpper, p=P[ex])))
    nl <- length(L); lev <- sprintf("L%.4f", L)
    res <- lapply(g$recorded, function(r){
      fc <- array(NA, c(nrow(r[[1]]$forecasts), length(methodsNames), length(experiments), nl),
                  dimnames=list(NULL, methodsNames, experiments, lev))
      sz <- matrix(NA, nl, length(experiments), dimnames=list(lev, experiments))
      for(ex in experiments){ x <- r[[ex]]
        for(i in seq_len(nl)){ pool <- poolAt(x$means, x$obs, qTab[i, ex]); sz[i, ex] <- length(pool)
          fc[,, ex, i] <- combineMethods(x$forecasts, x$ics, pool) } }
      list(mean=fc, size=sz)
    })
    met <- metricsOf(lapply(res, "[[", "mean"), g$holdout, g$inSample)
    load(resultsPath("alpha-equivalence.Rdata"))
    pdL <- list(RMSSE=met$RMSSE, poolSize=Reduce(`+`, lapply(res, "[[", "size"))/length(res),
                single=Reduce(`+`, lapply(res, function(x) x$size==1))/length(res)*100,
                p=P, clusters=pathData$eurostat$clusters, implied=pathData$eurostat$implied, L=L)
    save(pdL, file=logitFile)
} else {
    load(logitFile)
}

plotLogit <- function(file, xr, labelAt, lines=TRUE, highlight=NULL, points=TRUE, png=FALSE, ylimRMSSE=NULL, icWeights=TRUE, poolICW=FALSE){
    pd <- pdL; o <- order(pd$L); keep <- o[pd$L[o] >= xr[1] & pd$L[o] <= xr[2]]; x <- pd$L[keep]
    colours <- c("Pool Mean"="#D55E00", "Pool Median"="#0072B2", "IC Weights"="#009E73")
    show <- c("Pool Mean", "Pool Median"); ltys <- c("Pool Mean"=1, "Pool Median"=2)
    pchs <- if(points) c("Pool Mean"=16, "Pool Median"=17) else c(NA, NA)
    refs <- c("Mean"=2, "Median"=5)
    titles <- c(ETS="ETS family", ARIMA="ARIMA family", Cross="Across families")
    meanCI <- function(v){ ok <- !is.na(v); v <- v[ok]; n <- length(v); m <- mean(v)
        cl <- pd$clusters[ok]; G <- length(unique(cl)); se <- sqrt(G/(G-1)*sum(tapply(v-m, cl, sum)^2))/n
        c(m, m-1.96*se, m+1.96*se) }
    stats <- lapply(experiments, function(ex) sapply(keep, function(i) apply(pd$RMSSE[,, ex, i], 2, meanCI), simplify="array"))
    names(stats) <- experiments   # 3 x methods x levels
    ylim <- if(!is.null(ylimRMSSE)) ylimRMSSE else
        range(sapply(stats, function(s) range(s[, c(show, names(refs), "IC Weights", "IC Selection"), ]))) + c(-0.05, 0.05)
    labs <- sapply(labelAt, function(l) if(l < -0.5) paste0("10^", round(l)) else if(abs(l) < 0.5) "0.5" else paste0("1-10^", -round(l)))
    xAxis <- function(labels=TRUE){
        axis(1, at=seq(xr[1], xr[2], by=diff(xr)/16), labels=FALSE, tcl=-0.25)
        axis(1, at=labelAt, labels=if(labels) parse(text=labs) else FALSE)
    }
    vAt <- if(lines) c("0.05"=log10(0.05/0.95), NW=log10(median(pd$implied$hac$ETS)), AR=NA) else c("0.05"=log10(0.05/0.95))
    if(png) grDevices::png(file, width=9, height=9*9/16, units="in", res=90) else pdf(file, width=9, height=9*9/16)
    layout(matrix(c(1:6, 7, 7, 7), 3, 3, byrow=TRUE), heights=c(0.53, 0.47, lcm(1.3))); par(cex=1)
    hl <- function(bottom=FALSE){ if(is.null(highlight)) return(invisible()); u <- par("usr")
        rect(highlight[1], u[3], highlight[2], u[4], col=adjustcolor("grey50", 0.12), border="grey30", lty=2, lwd=1.2)
        # Label to the left of the box, low in the panel (clear of the curve), with an arrow to the box
        if(bottom){ ty <- u[3] + 0.2*(u[4]-u[3]); w <- diff(u[1:2]); tx <- highlight[1] - 0.12*w
            text(tx, ty, "Figure 5", cex=0.8, col="grey15", adj=c(1, 0.5))
            arrows(tx + 0.015*w, ty, highlight[1] - 0.008*w, ty, length=0.06, col="grey15") } }
    vlines <- function(ex){ v <- c("0.05"=log10(0.05/0.95))
        if(lines) v <- c(v, NW=log10(median(pd$implied$hac[[ex]])), AR=log10(median(pd$implied$sk[[ex]]))); v }
    for(ex in experiments){ s <- stats[[ex]]
        par(mar=c(1, 4.2, 2.5, 1.4), mgp=c(2.3, 0.7, 0))
        plot(x, s[1, "Pool Mean", ], type="n", xlim=xr, ylim=ylim, xaxt="n", xlab="", ylab="Mean RMSSE", main=titles[ex], xaxs="i",
             yaxs=if(is.null(ylimRMSSE)) "r" else "i")
        xAxis(FALSE); hl()
        abline(v=vlines(ex), col="grey55", lwd=if(lines) 1.2 else 2)
        for(m in names(refs)) abline(h=s[1, m, 1], col="grey35", lty=refs[m], lwd=1.5)
        for(m in show){ polygon(c(x, rev(x)), c(s[2, m, ], rev(s[3, m, ])), border=NA, col=adjustcolor(colours[m], 0.15))
            lines(x, s[2, m, ], col=colours[m], lty=3); lines(x, s[3, m, ], col=colours[m], lty=3)
            lines(x, s[1, m, ], col=colours[m], lty=ltys[m], lwd=2)
            if(points) points(x, s[1, m, ], col=colours[m], pch=pchs[m], cex=0.6) }
        if(icWeights) abline(h=s[1, "IC Weights", 1], col=colours["IC Weights"], lty=4, lwd=2.5)
        if(poolICW) lines(x, s[1, "Pool IC Weights", ], col=colours["IC Weights"], lty=1, lwd=2)
        # Reference lines above the y range: red upward triangles at the top with their values
        off <- names(refs)[s[1, names(refs), 1] > ylim[2]]
        # one row per line: a red upward triangle and the value
        u <- par("usr"); w <- diff(u[1:2]); h <- diff(u[3:4])
        for(j in seq_along(off)){
            yj <- u[4] - (0.07 + 0.11*(j-1))*h
            points(u[1] + 0.05*w, yj, pch=17, col="red", cex=1.1)
            text(u[1] + 0.05*w, yj, sprintf("%s %.2f", off[j], s[1, off[j], 1]), pos=4, offset=0.5, cex=0.7, col="grey20") }
        # IC Selection last, so that it stays visible next to IC Weights
        abline(h=s[1, "IC Selection", 1], col="#CC79A7", lty=1, lwd=1.3) }
    for(ex in experiments){ size <- pd$poolSize[keep, ex]
        par(mar=c(3.8, 4.2, 1, 1.4), mgp=c(2.3, 0.7, 0))
        plot(x, size, type="n", xlim=xr, ylim=c(0, pd$p[ex]), xaxt="n", yaxt="n", xlab="", ylab="Mean pool size", xaxs="i")
        # Ticks and grid every 5 models in all panels
        yt <- seq(5, pd$p[ex], 5); axis(2, at=yt, las=1, cex.axis=0.9, gap.axis=0)
        xAxis(); title(xlab=expression(alpha~"(logit scale)"), line=2.5); hl(TRUE)
        abline(h=pd$p[ex], col="grey40", lty=6)
        abline(h=1, col="#CC79A7", lty=1, lwd=1.3)   # IC Selection: a single model
        abline(v=vlines(ex), col="grey55", lwd=if(lines) 1.2 else 2)
        v <- vlines(ex); u <- par("usr")
        # "0.05" to the right of its line (the NW line is close on the left)
        # (the line is next to the right edge of the frame or of the shaded box: label just outside it)
        # Labels start below the line of all candidate models at the top
        ytop <- u[4] - 0.09*diff(u[3:4])
        if(lines){
            text(v[1], ytop, "0.05", srt=90, adj=c(1, -0.4), cex=0.75, col="grey20")
        }else{
            x05 <- if(!is.null(highlight)) highlight[2] else v[1]
            text(x05, ytop, "0.05", srt=90, adj=c(1, 1.3), cex=0.75, col="grey20")
        }
        if(lines) text(v[-1], ytop, c("NW", "AR"), srt=90, adj=c(1, -0.4), cex=0.75, col="grey20")
        lines(x, size, lwd=2); if(points) points(x, size, pch=16, cex=0.6) }
    par(mar=c(0, 0.2, 0, 0.2)); plot(0, 0, axes=FALSE, col="white", xlab="", ylab="")
    # Legend entries: name, colour, line type, line width, marker
    leg <- list(list("Pool Mean", colours[["Pool Mean"]], 1, 2, pchs[1]),
                list("Pool Median", colours[["Pool Median"]], 2, 2, pchs[2]),
                if(poolICW) list("Pool IC Weights", colours[["IC Weights"]], 1, 2, NA),
                list("Mean", "grey35", refs[["Mean"]], 1.5, NA), list("Median", "grey35", refs[["Median"]], 1.5, NA),
                if(icWeights) list("IC Weights", colours[["IC Weights"]], 4, 2.5, NA),
                list("IC Selection", "#CC79A7", 1, 1.3, NA), list("95% CI", "grey40", 3, 1, NA),
                list("All candidate models", "grey40", 6, 1, NA))
    leg <- Filter(Negate(is.null), leg)
    legend("center", horiz=TRUE, bty="n", cex=if(length(leg) > 8) 0.72 else 0.8, x.intersp=0.4, seg.len=1.8,
           text.width=NA, legend=paste0(sapply(leg, `[[`, 1), " "), col=sapply(leg, `[[`, 2), lty=sapply(leg, `[[`, 3),
           lwd=sapply(leg, `[[`, 4), pch=sapply(leg, `[[`, 5))
    invisible(dev.off())
}

fig5 <- c(-12, log10(0.1/0.9))
plotLogit(figurePath("revision-alpha-path.pdf"), fig5, c(-12, -9, -6, -3), ylimRMSSE=c(0.3, 0.7), icWeights=FALSE)
plotLogit(figurePath("revision-alpha-path-extended.pdf"), c(-160, 160), c(-120, 0, 120), lines=FALSE,
          highlight=fig5, points=FALSE, icWeights=FALSE)
cat("Done\n")
