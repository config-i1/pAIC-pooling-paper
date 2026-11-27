#### experiments/04-significance-level/01-alpha-path.R -- dependence corrections of the pooling test as a choice of alpha ####
# What:    A correction with long-run variance factor f widens the Nemenyi critical distance to
#          CD_f(alpha) = q_{alpha,p} sqrt(p(p+1) f / (12 T)), which is the plain critical distance at
#          the level alpha' with q_{alpha',p} = sqrt(f) q_{alpha,p}. So "hac" and "sk" are the plain
#          test at a series-specific alpha'. This script
#          (1) runs the plain test (correction "none") on a log grid of alpha, one fit per series
#              (poolingExperiment() of R/pooling-functions.R is reused as is; rmcb() and combineMethods()
#              are wrapped in its enclosing environment to record the mean ranks, the model
#              forecasts and the ICs, from which the pools at any alpha are formed exactly as
#              greybox::rmcb() does). The grid results at alpha = .01, .05, .10, .25 are checked
#              against results/01-accuracy/results-<dataset>.Rdata and metrics-<dataset>.Rdata (identical());
#          (2) computes the implied alpha' per series of "hac" and "sk" at nominal alpha = .05;
#          (3) finds the fixed alpha* at which the plain test gives the same mean pool size as
#              "hac" / "sk" and compares the pooled methods (plain at alpha* vs corrected) and the
#              pools themselves (Jaccard);
#          (4) draws the alpha path: relative geometric mean RMSSE and mean pool size against alpha.
#          Upper tail of the studentised range (df = Inf) below ~1e-8, where qtukey()/ptukey() fail,
#          is computed by quadrature: P(R > q) = p int phi(z) Phi(z)^(p-1) {1 - (1 - Phi(z-q)/Phi(z))^(p-1)} dz.
# Inputs:  data/*.Rdata, results/01-accuracy/{results,metrics}-<dataset>{,-hac}.Rdata,
#          results/03-dependence-corrections/{results,metrics}-<dataset>-sk.Rdata
# Outputs: results/04-significance-level/alpha-grid-<dataset>.Rdata (pools, combined forecasts, RMSSE, SAME per alpha;
#          mean ranks, model forecasts and ICs per series), results/04-significance-level/alpha-equivalence.Rdata,
#          results/04-significance-level/alpha-equivalence.txt,
#          results/figures/revision-alpha-path-{eurostatPreCOVID,tourism}.pdf (not in the paper; the Eurostat
#          figure fig:alphaPath is drawn by 02-alpha-path-logit.R)
# Usage:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCORES=30 \
#            Rscript experiments/04-significance-level/01-alpha-path.R    (about 3 min with 30 workers)
#          ALPHA_REFIT=0 reuses the saved results/04-significance-level/alpha-grid-*.Rdata (steps 2-4 only).
source("R/paths.R")
stopifnot(Sys.getenv("OPENBLAS_NUM_THREADS")=="1")
suppressMessages({
    source("R/pooling-functions.R")
    library(doMC)
})
registerDoMC(nCores())
source("R/table-functions.R")   # accuracyTable(), meanSE(), fmt(), loadMetrics()
source("R/alpha-functions.R")   # tailTukey(), critValue(), impliedAlpha(), poolAt(), metricsOf()

datasetNames <- c("eurostat", "eurostatPreCOVID", "tourism")
experiments <- c("ETS", "ARIMA", "Cross")
pooledMethods <- c("Pool Mean", "Pool Median", "Pool IC Weights")
alphaGrid <- c(0.25, 0.1, 0.05, 0.02, 0.01, 5e-3, 2e-3, 1e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8,
               1e-10, 1e-12, 1e-15, 1e-20, 1e-25, 1e-30, 1e-40)
alphaNames <- as.character(alphaGrid)

#### Step 1: one fit per series, recording what is needed to pool at any alpha ####
runSeries <- function(y, h){
    fitted <- fitAllModels(y, h)
    rec <- new.env()
    rec$k <- 0
    rec$exps <- list()
    nAlpha <- length(eval(formals(poolingExperiment)$alphas))
    env <- new.env(parent=globalenv())
    env$fitAllModels <- function(y, h) fitted
    env$rmcb <- function(data, level, outplot, correction){
        test <- greybox::rmcb(data, level=level, outplot="none", correction=correction)
        rec$k <- rec$k + 1
        ex <- experimentNames[ceiling(rec$k/nAlpha)]
        if(is.null(rec$exps[[ex]])) rec$exps[[ex]] <- list(means=test$mean, obs=nrow(data))
        test
    }
    env$combineMethods <- function(values, ics, pool){
        ex <- experimentNames[ceiling(rec$k/nAlpha)]
        if(nrow(values)==h && is.null(rec$exps[[ex]]$forecasts)){
            rec$exps[[ex]]$forecasts <- values
            rec$exps[[ex]]$ics <- ics
        }
        combineMethods(values, ics, pool)
    }
    pe <- poolingExperiment
    environment(pe) <- env
    out <- pe(y, h=h, correction="none")
    list(exps=rec$exps, pools=out$pools, mean=out$mean)
}

# Pools and combined forecasts at the levels alphaVec from the recorded per-series quantities
gridSeries <- function(r, alphaVec, exps=experimentNames){
    pools <- list()
    fc <- array(NA, c(nrow(r$exps[[1]]$forecasts), length(methodsNames), length(exps), length(alphaVec)),
                dimnames=list(paste0("h", seq_len(nrow(r$exps[[1]]$forecasts))), methodsNames, exps,
                              names(alphaVec)))
    for(ex in exps){
        x <- r$exps[[ex]]
        p <- length(x$means)
        pools[[ex]] <- list()
        for(a in seq_along(alphaVec)){
            pool <- poolAt(x$means, x$obs, critValue(alphaVec[a], p))
            pools[[ex]][[names(alphaVec)[a]]] <- pool
            fc[,,ex,a] <- combineMethods(x$forecasts, x$ics, pool)
        }
    }
    list(pools=pools, mean=fc)
}
refit <- Sys.getenv("ALPHA_REFIT", "1")=="1"
datasets <- buildDatasets()
gridAlphas <- setNames(alphaGrid, alphaNames)
for(d in datasetNames){
    if(!refit) break
    t0 <- Sys.time()
    h <- datasets[[d]]$h
    raw <- foreach(y=datasets[[d]]$series) %dopar% {
        tryCatch(runSeries(y, h=h), error=function(e) list(error=conditionMessage(e)))
    }
    stopifnot(!any(sapply(raw, function(r) !is.null(r$error))))
    names(raw) <- names(datasets[[d]]$series)
    grid <- lapply(raw, gridSeries, alphaVec=gridAlphas)
    holdout <- lapply(datasets[[d]]$series, function(y) tail(as.numeric(y), h))
    inSample <- lapply(datasets[[d]]$series, function(y) head(as.numeric(y), length(y)-h))
    met <- metricsOf(lapply(grid, "[[", "mean"), holdout, inSample)
    RMSSE <- met$RMSSE
    SAME <- met$SAME

    # Verification against the saved plain results (alpha = .01, .05, .10, .25)
    e0 <- new.env()
    load(resultsPath(paste0("results-", d, ".Rdata")), envir=e0)
    m0 <- loadMetrics(d)
    chk <- c(
        pipelinePools=all(mapply(function(r, s) identical(r$pools, s$pools), raw, e0$results)),
        pipelineMean=all(mapply(function(r, s) identical(r$mean, s$mean), raw, e0$results)),
        gridPools=all(mapply(function(g, s) all(sapply(experimentNames, function(ex)
            all(sapply(as.character(alphas), function(a) identical(g$pools[[ex]][[a]], s$pools[[ex]][[a]]))))),
            grid, e0$results)),
        gridMean=all(mapply(function(g, s) identical(unname(g$mean[,,, as.character(alphas)]), unname(s$mean)),
                            grid, e0$results)),
        RMSSE=identical(unname(RMSSE[,,, as.character(alphas)]), unname(m0$RMSSE)),
        SAME=identical(unname(SAME[,,, as.character(alphas)]), unname(m0$SAME)))
    cat(d, ": verification against saved plain results\n")
    print(chk)
    if(!all(chk)) stop("Grid results do not reproduce the saved plain results for ", d)

    pools <- lapply(grid, "[[", "pools")
    combined <- lapply(grid, "[[", "mean")
    recorded <- lapply(raw, "[[", "exps")
    save(alphaGrid, pools, combined, RMSSE, SAME, recorded, holdout, inSample, h,
         file=resultsPath(paste0("alpha-grid-", d, ".Rdata")))
    cat(d, ": ", length(raw), " series, ", round(as.numeric(Sys.time()-t0, units="mins"), 1), " min\n", sep="")
    rm(raw, grid, combined, recorded)
}

#### Steps 2-3: implied alpha', alpha* matching the mean pool size, accuracy comparison ####
load(dataPath("eurostatDataZoo.Rdata"))
clustersOf <- function(d) if(d=="tourism") NULL else eurostatMapping$geo
corrections <- c(hac="-hac", sk="-sk")
out <- character(0)
impliedTab <- NULL
matchTab <- NULL
accTab <- NULL
pathData <- list()
for(d in datasetNames){
    g <- new.env()
    load(resultsPath(paste0("alpha-grid-", d, ".Rdata")), envir=g)
    clusters <- clustersOf(d)
    nSeries <- length(g$recorded)
    corr <- lapply(corrections, function(s){
        e <- new.env()
        load(resultsPath(paste0("results-", d, s, ".Rdata")), envir=e)
        list(results=e$results, RMSSE=loadMetrics(paste0(d, s))$RMSSE)
    })
    pathData[[d]] <- list(RMSSE=g$RMSSE, poolSize=sapply(experiments, function(ex)
        sapply(alphaNames, function(a) mean(sapply(g$pools, function(pl) length(pl[[ex]][[a]]))))),
        p=sapply(experiments, function(ex) median(sapply(g$recorded, function(r) length(r[[ex]]$means)))),
        clusters=clusters, implied=list(), corrected=list())
    for(ex in experiments){
        pSeries <- sapply(g$recorded, function(r) length(r[[ex]]$means))
        sizeAt <- function(alpha) mean(sapply(g$recorded, function(r)
            length(poolAt(r[[ex]]$means, r[[ex]]$obs, critValue(alpha, length(r[[ex]]$means))))))
        for(cr in names(corrections)){
            f <- sapply(corr[[cr]]$results, function(r) r$longRunFactor[ex])
            implied <- mapply(impliedAlpha, f, pSeries)
            pathData[[d]]$implied[[cr]][[ex]] <- implied
            impliedTab <- rbind(impliedTab, data.frame(dataset=d, experiment=ex, correction=cr,
                medianF=median(f), median=median(implied), Q1=quantile(implied, 0.25, names=FALSE),
                Q3=quantile(implied, 0.75, names=FALSE), min=min(implied), max=max(implied)))

            # alpha*: plain mean pool size = corrected mean pool size (both at nominal .05).
            # Start from linear interpolation of log10(alpha) on the grid, then bisect on log10(alpha)
            # (mean pool size is a non-increasing step function of alpha).
            corrPools <- lapply(corr[[cr]]$results, function(r) r$pools[[ex]][["0.05"]])
            target <- mean(sapply(corrPools, length))
            sizes <- pathData[[d]]$poolSize[, ex]
            alphaInterp <- 10^approx(sizes, log10(alphaGrid), xout=target, ties=mean)$y
            lo <- -60; hi <- log10(0.5)
            for(it in 1:60){
                mid <- (lo+hi)/2
                if(sizeAt(10^mid) >= target) lo <- mid else hi <- mid
            }
            # Of the two sides of the step, take the one closer to the target
            alphaStar <- if(abs(sizeAt(10^lo)-target) <= abs(sizeAt(10^hi)-target)) 10^lo else 10^hi
            star <- lapply(g$recorded, function(x) gridSeries(list(exps=x), c(star=alphaStar), exps=ex))
            starPools <- lapply(star, function(s) s$pools[[ex]][["star"]])
            starFc <- lapply(star, function(s){
                fc <- array(NA, c(dim(s$mean)[1:2], length(experimentNames), 1),
                            dimnames=list(NULL, methodsNames, experimentNames, "star"))
                fc[,, ex, 1] <- s$mean[,, ex, 1]
                fc
            })
            Mstar <- metricsOf(starFc, g$holdout, g$inSample)$RMSSE[,, ex, 1]
            Mcorr <- corr[[cr]]$RMSSE[,, ex, "0.05"]
            jac <- mapply(function(a, b) length(intersect(a, b)) / length(union(a, b)), starPools, corrPools)
            matchTab <- rbind(matchTab, data.frame(dataset=d, experiment=ex, correction=cr,
                targetSize=target, alphaInterp=alphaInterp, alphaStar=alphaStar,
                achievedSize=mean(sapply(starPools, length)), medianImplied=median(implied),
                jaccardMean=mean(jac), jaccardMedian=median(jac), identicalShare=mean(jac==1),
                corPoolSize=cor(sapply(starPools, length), sapply(corrPools, length))))
            pathData[[d]]$corrected[[cr]][[ex]] <- list(size=target, rel=accuracyTable(Mcorr, clusters)$Rel)
            accStar <- accuracyTable(Mstar, clusters)
            accCorr <- accuracyTable(Mcorr, clusters)
            acc0 <- accuracyTable(g$RMSSE[,, ex, "0.05"], clusters)
            for(m in pooledMethods){
                # Paired difference in log RMSSE, plain(alpha*) - corrected, with clustered CI
                dl <- log(Mstar[, m] / Mcorr[, m])
                s <- meanSE(dl, clusters)
                ci <- exp(mean(dl) + c(0, -1, 1) * qt(0.975, s["df"]) * s["se"])
                accTab <- rbind(accTab, data.frame(dataset=d, experiment=ex, correction=cr, method=m,
                    meanPlain05=acc0$Mean[m], meanStar=accStar$Mean[m], meanCorr=accCorr$Mean[m],
                    relPlain05=acc0$Rel[m], relStar=accStar$Rel[m], relStarLow=accStar$RelLow[m],
                    relStarHigh=accStar$RelHigh[m], relCorr=accCorr$Rel[m], relCorrLow=accCorr$RelLow[m],
                    relCorrHigh=accCorr$RelHigh[m], rankPlain05=acc0$Rank[m], rankStar=accStar$Rank[m],
                    rankCorr=accCorr$Rank[m], ratioStarCorr=ci[1], ratioLow=ci[2], ratioHigh=ci[3],
                    winStarShare=mean(Mstar[, m] < Mcorr[, m]), tieShare=mean(Mstar[, m]==Mcorr[, m])))
            }
        }
    }
}
rownames(impliedTab) <- rownames(matchTab) <- rownames(accTab) <- NULL
save(impliedTab, matchTab, accTab, pathData, file=resultsPath("alpha-equivalence.Rdata"))
txt <- c("==== Implied alpha' of the corrected tests at nominal alpha = .05 (per series)",
         capture.output(print(format(impliedTab, digits=3), row.names=FALSE)),
         "", "==== alpha* with the plain test: same mean pool size as the corrected test",
         capture.output(print(format(matchTab, digits=3), row.names=FALSE)),
         "", "==== Pooled methods: plain at .05, plain at alpha*, corrected (RMSSE)",
         "     rel* = rel. geo. mean vs IC Selection [CI clustered by country, iid for tourism];",
         "     ratioStarCorr = geo. mean of RMSSE(plain alpha*) / RMSSE(corrected) [CI]",
         capture.output(print(format(accTab, digits=3), row.names=FALSE)))
writeLines(txt, resultsPath("alpha-equivalence.txt"))

#### Step 4: alpha path figures ####
# x axis: alpha on a log scale, 0.25 to alphaMin. pd: path data (pathData[[d]] or an extension of it);
# grid: the levels of pd; corrections: draw the NW and AR lines; tickPowers/labelPowers: minor ticks
# and labelled ticks at 10^-k. Mean and Median of all models are drawn as grey reference lines.
pchs <- c("Pool Mean"=16, "Pool Median"=17)
plotAlphaPath <- function(d, file, alphaMin=1e-12, width=9, aspect=16/9, logx=TRUE, pd=pathData[[d]],
                          grid=alphaGrid, corrections=TRUE, tickPowers=0:12, labelPowers=c(3, 6, 9, 12), points=TRUE, absolute=FALSE, highlight=NULL){
    if(!points) pchs[] <- NA
    keep <- grid >= alphaMin
    ag <- grid[keep]
    colours <- c("Pool Mean"="#D55E00", "Pool Median"="#0072B2", "IC Weights"="#009E73")
    show <- c("Pool Mean", "Pool Median")
    ltys <- c("Pool Mean"=1, "Pool Median"=2)
    refs <- c("Mean"=2, "Median"=5)    # line types of the reference lines (all models)
    labels <- c(ETS="ETS family", ARIMA="ARIMA family", Cross="Across families")
    xlim <- range(ag)
    rels <- lapply(experiments, function(ex) sapply(which(keep), function(a)
        unlist(accuracyTable(pd$RMSSE[,, ex, a], pd$clusters)[c("Rel", "RelLow", "RelHigh")])))
    if(absolute){
        # Mean RMSSE over series with 95% intervals, standard errors clustered by country
        # (independent series when there are no clusters)
        meanCI <- function(x){
            ok <- !is.na(x); x <- x[ok]; n <- length(x); m <- mean(x)
            if(is.null(pd$clusters)){
                se <- sd(x)/sqrt(n)
            }else{
                cl <- pd$clusters[ok]; G <- length(unique(cl))
                se <- sqrt(G/(G-1)*sum(tapply(x-m, cl, sum)^2))/n
            }
            c(m, m-1.96*se, m+1.96*se)
        }
        rels <- lapply(experiments, function(ex) sapply(which(keep), function(a){
            ci <- apply(pd$RMSSE[,, ex, a], 2, meanCI)
            c(ci[1,], ci[2,], ci[3,])
        }))
    }
    rels <- lapply(rels, function(r) array(r, c(length(methodsNames), 3, length(ag)),
                                           dimnames=list(methodsNames, c("Rel", "Low", "High"), NULL)))
    names(rels) <- experiments
    ylimRel <- if(absolute) range(sapply(rels, function(r) range(r[c(show, names(refs), "IC Weights", "IC Selection"), "Rel", ],
                                                                 r[show, c("Low", "High"), ]))) + c(-0.05, 0.05)
               else range(1, sapply(rels, function(r) range(r[c(show, "IC Weights"), c("Low", "High"), ],
                                                        r[names(refs), "Rel", 1])))
    medImplied <- function(cr, ex) median(pd$implied[[cr]][[ex]])
    vAt <- function(ex) if(corrections) c("0.05"=0.05, NW=medImplied("hac", ex), AR=medImplied("sk", ex)) else c("0.05"=0.05)
    # Range of another figure (highlight = c(lower, upper) alpha): light box with dashed edge
    drawHighlight <- function(label=FALSE){
        if(is.null(highlight)) return(invisible())
        u <- par("usr")
        rect(highlight[1], u[3], 10^u[2], u[4], col=adjustcolor("grey50", 0.12), border=NA)
        abline(v=highlight[1], lty=2, lwd=1.5, col="grey30")
        if(label) text(highlight[1], u[3] + 0.5*(u[4]-u[3]), "Figure 5", srt=90, adj=c(0.5, -0.4),
                       cex=0.75, col="grey20")
    }
    # Labelled ticks at 10^-labelPowers; the nominal 0.05 is marked by its own vertical line.
    # Labels only under the pool-size panels (the panels share the x axis).
    xAxis <- function(labels=TRUE){
        if(!logx){
            axis(1, at=seq(0, 0.25, 0.01), labels=FALSE, tcl=-0.25)
            axis(1, at=seq(0, 0.25, 0.05), labels=if(labels) c("0", "0.05", "0.10", "0.15", "0.20", "0.25") else FALSE)
            return(invisible())
        }
        axis(1, at=10^-tickPowers, labels=FALSE, tcl=-0.25)
        labs <- if(labels) parse(text=paste0("10^-", labelPowers)) else FALSE
        axis(1, at=10^-labelPowers, labels=labs)
    }
    pdf(file, width=width, height=width/aspect)
    # Legend row of fixed height (one row of text); the panels share the rest
    layout(matrix(c(1:6, 7, 7, 7), 3, 3, byrow=TRUE), heights=c(0.53, 0.47, lcm(1.3)))
    # layout() with three rows shrinks the text to 0.66; restore the full size
    par(cex=1)
    for(ex in experiments){
        r <- rels[[ex]]
        par(mar=c(1, 4.2, 2.5, 1.1), mgp=c(2.3, 0.7, 0))
        plot(ag, r["Pool Mean", "Rel", ], log=if(logx) "x" else "", xlim=if(logx) xlim else c(0, 0.25), ylim=ylimRel, type="n", xaxt="n",
             xlab="", ylab=if(absolute) "Mean RMSSE" else "Relative RMSSE", main=labels[ex])
        xAxis(labels=FALSE)
        drawHighlight()
        grid(nx=NA, ny=NULL, col="grey")
        abline(h=if(absolute) r["IC Selection", "Rel", 1] else 1, col="black", lwd=1)
        abline(v=vAt(ex), col="grey55", lwd=2)
        for(m in names(refs)){
            abline(h=r[m, "Rel", 1], col="grey35", lty=refs[m], lwd=1.5)
        }
        for(m in show){
            polygon(c(ag, rev(ag)), c(r[m, "Low", ], rev(r[m, "High", ])), border=NA,
                    col=adjustcolor(colours[m], 0.15))
            lines(ag, r[m, "Low", ], col=colours[m], lty=3)
            lines(ag, r[m, "High", ], col=colours[m], lty=3)
            lines(ag, r[m, "Rel", ], col=colours[m], lty=ltys[m], lwd=2)
            if(points) points(ag, r[m, "Rel", ], col=colours[m], pch=pchs[m], cex=0.7)
        }
        # IC Weights on top of the bands, so that it stays visible
        abline(h=r["IC Weights", "Rel", 1], col=colours["IC Weights"], lty=4, lwd=2.5)
    }
    for(ex in experiments){
        par(mar=c(3.8, 4.2, 1, 1.1), mgp=c(2.3, 0.7, 0))
        size <- pd$poolSize[keep, ex]
        plot(ag, size, log=if(logx) "x" else "", xlim=if(logx) xlim else c(0, 0.25), ylim=c(1, pd$p[ex]), type="n", xaxt="n",
             xlab="", ylab="Mean pool size")
        xAxis()
        title(xlab=if(logx) expression(alpha~"(log scale)") else expression(alpha), line=2.5)
        drawHighlight(label=TRUE)
        grid(nx=NA, ny=NULL, col="grey")
        abline(h=pd$p[ex], col="grey40", lty=1)
        abline(v=vAt(ex), col="grey55", lwd=2)
        # nominal 0.05 label to the right of its line, the corrected ones to the left (the lines are close)
        text(vAt(ex)[1], pd$p[ex]*0.97, "0.05", srt=90, adj=c(1, if(corrections) 1.3 else -0.4), cex=0.75, col="grey20")
        if(corrections){
            text(vAt(ex)[-1], pd$p[ex]*0.97, c("NW", "AR"), srt=90, adj=c(1, -0.4), cex=0.75, col="grey20")
        }
        lines(ag, size, lwd=2)
        if(points) points(ag, size, pch=16, cex=0.7)
    }
    par(mar=c(0, 0.2, 0, 0.2))
    plot(0, 0, axes=FALSE, col="white", xlab="", ylab="")
    first <- if(absolute) "IC Selection" else character(0)
    legend("center", horiz=TRUE, bty="n", cex=0.8, x.intersp=0.5, text.width=NA,
           legend=paste0(c("Pool Mean", "Pool Median", "Mean", "Median", "IC Weights", first, "95% CI",
                    "All candidate models"), " "),
           col=c(colours[show], "grey35", "grey35", colours["IC Weights"], if(absolute) "black", "grey40", "grey40"),
           lty=c(1, 2, refs, 4, if(absolute) 1, 3, 1), lwd=c(2, 2, 1.5, 1.5, 2.5, if(absolute) 1, 1, 1),
           pch=c(pchs, NA, NA, NA, if(absolute) NA, NA, NA))
    dev.off()
}
# Eurostat Figure 5 and the extended path: experiments/04-significance-level/02-alpha-path-logit.R
plotAlphaPath("eurostatPreCOVID", figurePath("revision-alpha-path-eurostatPreCOVID.pdf"), absolute=TRUE)
plotAlphaPath("tourism", figurePath("revision-alpha-path-tourism.pdf"), absolute=TRUE)

# Step 5 (the path to the full pool and to a single model) is in experiments/04-significance-level/02-alpha-path-logit.R
cat("Done\n")
