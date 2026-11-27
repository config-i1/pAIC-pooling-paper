#### experiments/04-significance-level/03-full-pool-alpha.R -- level at which the pool contains all candidate models ####
# What:    For each series and experiment (Eurostat, full sample), the significance level below
#          which the standard Nemenyi test (as greybox::rmcb) keeps every candidate in the pool.
#          The pool contains model i iff |mean rank_i - best mean rank| <= q * s, with
#          s = sqrt(p(p+1)/(12 T)); so all models are kept iff q >= gap / s, gap = range of the mean
#          ranks, and the level is the upper tail of the studentised range at that q. Tails below
#          1e-300 use the pairwise bound p(p-1) Phi(-q/sqrt 2), accurate in the far tail.
#          Also traces the mean pool size over the whole range of levels.
# Inputs:  results/04-significance-level/alpha-grid-eurostat.Rdata (mean ranks per series, from experiments/04-significance-level/01-alpha-path.R)
# Outputs: results/figures/full-pool-alpha.pdf (+ .png), results/04-significance-level/full-pool-alpha.txt
# Usage:   Rscript experiments/04-significance-level/03-full-pool-alpha.R   (from the repository root)
source("R/paths.R")
e <- new.env()
load(resultsPath("alpha-grid-eurostat.Rdata"), envir=e)
experiments <- c(ETS="ETS family", ARIMA="ARIMA family", Cross="Across families")

tailTukey <- function(q, p){
    f <- function(z){
        la <- pnorm(z, log.p=TRUE)
        lb <- pnorm(z-q, log.p=TRUE)
        dnorm(z) * exp((p-1)*la) * (-expm1((p-1)*log1p(-exp(lb-la))))
    }
    p * integrate(f, -12, q+12, subdivisions=1000L, rel.tol=1e-12, abs.tol=0)$value
}
# log10 of the upper tail of the studentised range (df = Inf)
log10Tail <- function(q, p){
    if(q < 30){
        v <- tailTukey(q, p)
        if(v > 1e-300) return(log10(v))
    }
    (log(p*(p-1)) + pnorm(-q/sqrt(2), log.p=TRUE)) / log(10)
}

rows <- NULL
paths <- list()
for(ex in names(experiments)){
    x <- lapply(e$recorded, function(r) r[[ex]])
    p <- length(x[[1]]$means)
    s <- sapply(x, function(r) sqrt(p*(p+1)/(12*r$obs)))
    # q at which each model joins the pool, per series
    qJoin <- lapply(seq_along(x), function(i) (x[[i]]$means - min(x[[i]]$means)) / s[i])
    qFull <- sapply(qJoin, max)
    lFull <- sapply(qFull, log10Tail, p=p)
    rows <- rbind(rows, data.frame(experiment=ex, p=p, median=median(lFull), q90=quantile(lFull, 0.1),
                                   min=min(lFull)))
    # Mean pool size and share of complete pools along a grid of q
    qGrid <- seq(qtukey(0.75, p, Inf), max(qFull), length.out=400)
    paths[[ex]] <- data.frame(l=sapply(qGrid, log10Tail, p=p),
                              size=sapply(qGrid, function(q) mean(sapply(qJoin, function(j) sum(j <= q)))),
                              full=sapply(qGrid, function(q) 100*mean(qFull <= q)), p=p)
}
rownames(rows) <- NULL
writeLines(c("log10 of the level below which all candidates are pooled (357 series)",
             capture.output(print(rows, digits=3, row.names=FALSE))), resultsPath("full-pool-alpha.txt"))
print(rows, digits=3, row.names=FALSE)

drawFull <- function(){
    layout(matrix(1:6, 2, 3), heights=c(0.5, 0.5))
    par(cex=1, mgp=c(2.3, 0.7, 0))
    for(ex in names(experiments)){
        d <- paths[[ex]]
        xl <- range(d$l)
        par(mar=c(1, 4.2, 2.5, 1.1))
        plot(d$l, d$size, type="l", lwd=2, xlim=xl, ylim=c(1, d$p[1]), xaxt="n", xlab="",
             ylab="Mean pool size", main=experiments[ex])
        axis(1, labels=FALSE)
        grid(nx=NA, ny=NULL, col="grey")
        abline(h=d$p[1], col="grey40", lty=2)
        abline(v=log10(0.05), col="grey55", lwd=2)
        par(mar=c(3.8, 4.2, 1, 1.1))
        plot(d$l, d$full, type="l", lwd=2, xlim=xl, ylim=c(0, 100), xaxt="n", xlab="",
             ylab="All models pooled (%)")
        at <- seq(0, -160, -40)
        axis(1, at=at, labels=parse(text=ifelse(at==0, "1", paste0("10^", at))))
        title(xlab=expression(alpha~"(log scale)"), line=2.5)
        grid(nx=NA, ny=NULL, col="grey")
        abline(v=log10(0.05), col="grey55", lwd=2)
    }
}
pdf(figurePath("full-pool-alpha.pdf"), width=9, height=9*9/16)
drawFull()
invisible(dev.off())
png(figurePath("full-pool-alpha.png"), width=9, height=9*9/16, units="in", res=90)
drawFull()
invisible(dev.off())
