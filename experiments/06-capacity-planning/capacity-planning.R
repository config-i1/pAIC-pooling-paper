#### experiments/06-capacity-planning/capacity-planning.R -- capacity planning (Section 6) ####
# What:    One-step-ahead capacity = point forecast + empirical quantile of the in-sample
#          one-step residuals of each combination (service levels 0.90, 0.95, 0.99), cross-family
#          experiment, alpha = 0.05 pools. Run for both pool types:
#            validation pools (10 methods, incl. Val Selection / Val Weights / Pool Val Weights)
#            pAICc / qpAICc pools (the 7 methods of the paper)
#          The combined in-sample residuals are stored by R/pooling-functions.R (combinedResiduals).
# Inputs:  results/01-accuracy/results-eurostat[-ic][-hac].Rdata
# Outputs: results/tables/validation-capacity-<pool>.tex
#          results/figures/validation-capacity-<pool>.pdf     <pool> = validation | ic
#          results/tables/validation-capacity-combined.{tex,pdf} (both pool types, Section 6 table)
#          results/tables/validation-capacity-combined-se.{tex,pdf} (its standard errors)
#          results/figures/validation-capacity-combined.pdf (Section 6 figure; CAP_PNG=1 adds a .png)
# Usage:   Rscript experiments/06-capacity-planning/capacity-planning.R   (from the repository root)
#          MAIN_CORRECTION=none|hac selects the pooling test (default none).
source("R/paths.R")
suppressMessages(library(greybox))
# methodsNames comes from each results file (10 or 7 methods)
fmt <- function(x, digits=3) formatC(x, format="f", digits=digits)

#### Capacity planning ####
serviceLevels <- c(0.90, 0.95, 0.99)
capacityArray <- function(d, ex){
    load(resultsPath(paste0("results-", d, ".Rdata")))
    ok <- sapply(results, function(r) is.null(r$error))
    stopifnot(all(sapply(results[ok], function(r) !is.null(r$combinedResiduals))))
    methodsNames <- dimnames(results[[which(ok)[1]]]$mean)[[2]]
    if(any(!ok)) cat(d, ": ", sum(!ok), " series with errors dropped\n", sep="")
    results <- results[ok]; inSample <- inSample[ok]; holdout <- holdout[ok]
    nSeries <- length(results)
    cap <- array(NA, c(nSeries, length(methodsNames), length(serviceLevels), 3),
                 dimnames=list(NULL, methodsNames, serviceLevels, c("SL", "LostSales", "Unsold")))
    for(i in seq_len(nSeries)){
        scale <- mean(abs(diff(inSample[[i]])))
        q <- apply(results[[i]]$combinedResiduals[,,ex], 2, quantile, probs=serviceLevels, na.rm=TRUE)
        capacity <- t(sweep(q, 2, results[[i]]$mean[1,,ex,"0.05"], "+"))
        a <- holdout[[i]][1]
        cap[i,,,1] <- a <= capacity
        cap[i,,,2] <- pmax(0, a - capacity) / scale
        cap[i,,,3] <- pmax(0, capacity - a) / scale
    }
    cap
}
writeCapacityTable <- function(cap, file, caption, label){
    methodsNames <- dimnames(cap)[[2]]
    m <- apply(cap, c(2,3,4), mean)
    se <- apply(cap, c(2,3,4), sd) / sqrt(dim(cap)[1])
    panels <- c(SL="Achieved service level", LostSales="Scaled lost sales", Unsold="Scaled unsold places")
    lines <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering",
               paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               "\\renewcommand{\\arraystretch}{0.85}", "\\begin{tabular}{lccc}", "\\toprule",
               paste0("Target service level & ", paste(fmt(serviceLevels, 2), collapse=" & "), " \\\\"), "\\midrule")
    for(k in names(panels)){
        # Best in bold: closest to the target for the service level, lowest for the costs
        cells <- sapply(as.character(serviceLevels), function(s){
            v <- fmt(m[,s,k]); score <- if(k=="SL") abs(as.numeric(v) - as.numeric(s)) else as.numeric(v)
            v[score==min(score)] <- paste0("\\textbf{", v[score==min(score)], "}")
            paste0(v, " (", fmt(se[,s,k]), ")")
        })
        lines <- c(lines, paste0(" & \\multicolumn{3}{c}{", panels[k], "} \\\\"), "\\cmidrule{2-4}",
                   paste0(methodsNames, " & ", apply(cells, 1, paste, collapse=" & "), " \\\\"))
        if(k!="Unsold") lines <- c(lines, "\\midrule")
    }
    lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
    writeLines(lines, file)
}
# device: "pdf" or "png"; 10 methods exceed the 9 Okabe-Ito colours, so the validation methods are
# drawn in fixed colours shared by both pool types (same method = same colour/line in both figures)
methodColours <- c("IC Selection"="#E69F00", "IC Weights"="#56B4E9", "Val Selection"="#882255",
                   "Val Weights"="#CC79A7", "Mean"="#009E73", "Median"="#F0E442",
                   "Pool Mean"="#0072B2", "Pool Median"="#D55E00", "Pool IC Weights"="#000000",
                   "Pool Val Weights"="#999999")
plotCapacity <- function(cap, file, main=""){
    methodsNames <- dimnames(cap)[[2]]
    m <- apply(cap, c(2,3,4), mean)
    nMethods <- length(methodsNames)
    colours <- methodColours[methodsNames]
    ltys <- match(methodsNames, names(methodColours))
    if(grepl("png$", file)) png(file, width=8, height=5, units="in", res=150) else pdf(file, width=8, height=5)
    layout(matrix(c(1,2,3,2),2,2), widths=c(0.5,0.5), heights=c(0.85,0.15))
    par(mar=c(5,4,4,1), oma=c(0,0,ifelse(main=="",0,1.5),0))
    plot(serviceLevels, m[1,,1], ylim=range(c(m[,,1], serviceLevels)), xlim=c(0.9,1),
         xlab="Target SL", ylab="Achieved SL", type="n", main="Service level")
    grid(col="grey")
    abline(a=0, b=1, col="grey", lty=2)
    for(i in 1:nMethods){
        lines(serviceLevels, m[i,,1], col=colours[i], lty=ltys[i], lwd=2)
        points(serviceLevels, m[i,,1], pch=0:2, col=colours[i])
    }
    par(mar=c(0,0.2,0,0.2))
    plot(0, 0, axes=FALSE, col="white")
    legend("left", legend=methodsNames, col=colours, lty=ltys, lwd=2, ncol=3, cex=0.85)
    legend("right", legend=paste0("SL=", serviceLevels), pch=0:2, lwd=1)
    par(mar=c(5,4,4,1))
    plot(m[1,,2], m[1,,3], xlim=range(m[,,2]), ylim=range(m[,,3]),
         xlab="Scaled lost sales", ylab="Scaled unsold places", type="n", main="Scaled capacity")
    grid(col="grey")
    for(i in 1:nMethods){
        lines(m[i,,2], m[i,,3], col=colours[i], lty=ltys[i], lwd=2)
        points(m[i,,2], m[i,,3], pch=0:2, col=colours[i])
    }
    if(main!="") mtext(main, outer=TRUE, cex=1.1)
    dev.off()
}

#### Produce the tables and the figures ####
mainCorrection <- Sys.getenv("MAIN_CORRECTION", "none")
suffixes <- c(none="", hac="-hac")
stopifnot(mainCorrection %in% names(suffixes))
pools <- c(validation="", ic="-ic")
caps <- list()
poolLabels <- c(validation="validation-MSE pools", ic="pAICc / qpAICc pools")
for(p in names(pools)){
    main <- paste0("eurostat", pools[p], suffixes[mainCorrection])
    capCross <- capacityArray(main, "Cross")
    tag <- paste0(p, suffixes[mainCorrection])
    caps[[p]] <- capCross
    writeCapacityTable(capCross, tablePath(paste0("validation-capacity-", tag, ".tex")),
                       paste0("Capacity planning across model families (Eurostat, ", poolLabels[p],
                              "): mean over series (standard error in parentheses)."),
                       paste0("tab:capacity-", tag))
    for(ext in "pdf"){
        plotCapacity(capCross, figurePath(paste0("validation-capacity-", tag, ".", ext)),
                     main=paste0("Eurostat, across families, ", poolLabels[p]))
    }
    m <- apply(capCross, c(2,3,4), mean)
    cat("\n==== ", poolLabels[p], " (", dim(capCross)[1], " series) ====\n", sep="")
    print(round(cbind(SL=m[,,"SL"], Lost=m[,,"LostSales"], Unsold=m[,,"Unsold"]), 3))
}

#### Combined table: both pool types ####
# Rows: the unpooled methods (identical in both runs, taken from the validation run), then the pools
# of each type. Columns: achieved SL, scaled lost sales, scaled unsold places at each target level.
# Mean over series; best per column in bold (closest to target for SL, lowest for the costs).
tag <- sub("^validation", "", paste0("validation", suffixes[mainCorrection]))
mV <- apply(caps$validation, c(2,3,4), mean); mI <- apply(caps$ic, c(2,3,4), mean)
unp <- c("IC Selection", "IC Weights", "Val Selection", "Val Weights", "Mean", "Median")
poolI <- c("Pool Mean", "Pool Median", "Pool IC Weights")
poolV <- c("Pool Mean", "Pool Median", "Pool IC Weights", "Pool Val Weights")
flat <- function(m, r) do.call(cbind, lapply(c("SL","LostSales","Unsold"), function(k) m[r,,k,drop=FALSE][,,1]))
M <- rbind(flat(mV, unp), flat(mI, poolI), flat(mV, poolV))
groups <- list(list("Unpooled", unp), list("Pools from pAICc / qpAICc", poolI), list("Pools from validation MSE", poolV))
targets <- rep(serviceLevels, 3)
score <- sweep(M, 2, ifelse(seq_len(9)<=3, targets, 0), "-"); score[,1:3] <- abs(score[,1:3])
txt <- fmt(M); best <- sweep(round(score,3), 2, apply(round(score,3), 2, min), "==")
cap <- paste0("Capacity planning across model families (Eurostat, alpha = 0.05): pAICc / qpAICc and validation-MSE pools. ",
              "Mean over ", dim(caps$validation)[1], " series. Best per column in bold: closest to the target for the service level, lowest for the costs.")
# LaTeX
L <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering", paste0("\\caption{", cap, "}"),
       paste0("\\label{tab:capacity-combined", tag, "}"), "\\begin{tabular}{lccccccccc}", "\\toprule",
       " & \\multicolumn{3}{c}{Achieved service level} & \\multicolumn{3}{c}{Scaled lost sales} & \\multicolumn{3}{c}{Scaled unsold places} \\\\",
       "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
       paste0("Target & ", paste(rep(fmt(serviceLevels,2),3), collapse=" & "), " \\\\"))
i <- 0
for(g in groups){
    L <- c(L, "\\midrule", paste0("\\multicolumn{10}{l}{", g[[1]], "} \\\\"))
    for(r in g[[2]]){ i <- i+1
        v <- ifelse(best[i,], paste0("\\textbf{", txt[i,], "}"), txt[i,])
        L <- c(L, paste0("\\quad ", r, " & ", paste(v, collapse=" & "), " \\\\")) }
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), tablePath(paste0("validation-capacity-combined", tag, ".tex")))
# PDF / PNG rendering with base graphics (no LaTeX installed)
drawTable <- function(file){
    if(grepl("png$", file)) png(file, width=10, height=5.2, units="in", res=150) else pdf(file, width=10, height=5.2)
    par(mar=c(0,0,0,0)); plot(0,0,type="n",xlim=c(0,1),ylim=c(0,1),axes=FALSE,xaxs="i",yaxs="i")
    xs <- c(0.02, 0.29 + (0:8)*0.078 + (0:8 %/% 3)*0.012); dy <- 0.040; y <- 0.95
    text(0.5, y, strwrap(cap, 150)[1], cex=0.8); y <- y - 0.033
    for(l in strwrap(cap,150)[-1]){ text(0.5, y, l, cex=0.8); y <- y-0.033 }
    y <- y - 0.02; segments(0.01, y, 0.99, y, lwd=1.5); y <- y - dy*0.8
    for(b in 0:2){ cx <- mean(xs[2+3*b+0:2]); text(cx, y, c("Achieved service level","Scaled lost sales","Scaled unsold places")[b+1], cex=0.8)
        segments(xs[2+3*b]-0.03, y-dy*0.45, xs[4+3*b]+0.03, y-dy*0.45, lwd=0.6) }
    y <- y - dy; text(xs[1], y, "Target", adj=0, cex=0.8); text(xs[-1], y, rep(fmt(serviceLevels,2),3), cex=0.8)
    i <- 0
    for(g in groups){
        y <- y - dy*0.6; segments(0.01, y, 0.99, y, lwd=0.6); y <- y - dy*0.6
        text(xs[1], y, g[[1]], adj=0, cex=0.8, font=3)
        for(r in g[[2]]){ i <- i+1; y <- y - dy
            text(xs[1]+0.02, y, r, adj=0, cex=0.8); text(xs[-1], y, txt[i,], cex=0.8, font=ifelse(best[i,],2,1)) }
    }
    y <- y - dy*0.6; segments(0.01, y, 0.99, y, lwd=1.5); cat("last y:", y, "\n")
    dev.off()
}
for(ext in "pdf") drawTable(tablePath(paste0("validation-capacity-combined", tag, ".", ext)))

#### Combined figure: both pool types in one plot ####
# Rows: pAICc / qpAICc pools, validation-MSE pools. Columns: service level, scaled capacity.
# Shared axis ranges per column, one legend for all methods (same colour and line type per method
# in both rows), no legend boxes, plain (non-bold) titles.
# Formatting as the sensitivity figures (experiments/09-tables-figures/02-pool-sensitivity.R): 7.5in wide for full text width, 9pt text,
# all text black and regular weight, RColorBrewer Set1 colours (same colour per method as there where
# the method appears in both), compact legend.
set1 <- RColorBrewer::brewer.pal(9, "Set1")
# Clustered encoding: colour = how the forecasts are combined (same colour with or without a pool, as in
# 02-pool-sensitivity.R), line type = group: solid for pooled, dashed for unpooled combinations,
# dot-dash for single-model selection.
combColours <- c("Mean"=set1[2], "Median"=set1[1], "IC Weights"=set1[3], "Val Weights"=set1[4],
                 "Pool Mean"=set1[2], "Pool Median"=set1[1], "Pool IC Weights"=set1[3], "Pool Val Weights"=set1[4],
                 "IC Selection"=set1[5], "Val Selection"=set1[7])
# Selections: dot-dash and a heavier line, as R renders thin dotted lines faintly
combLty <- setNames(c(rep("dashed", 4), rep("solid", 4), "dotdash", "dotdash"), names(combColours))
combLwd <- setNames(c(rep(1.6, 8), 2.2, 2.2), names(combColours))
plotCapacityCombined <- function(caps, file){
    ms <- lapply(caps, function(cp) apply(cp, c(2,3,4), mean))
    allM <- names(combColours)
    shortLab <- c(ic="pAICc/qpAICc", validation="Validation MSE")
    if(grepl("png$", file)) png(file, width=5.6, height=5.0, units="in", res=200, pointsize=10) else pdf(file, width=5.6, height=5.0, pointsize=10)
    layout(matrix(c(1,2,3,4,5,5), 3, 2, byrow=TRUE), heights=c(0.42,0.42,0.16))
    par(cex=1, mar=c(2.9,3.4,1.5,0.8), las=1, cex.axis=1, cex.lab=1, cex.main=1, font=1, font.axis=1,
        font.lab=1, font.main=1, mgp=c(1.8,0.5,0), tcl=-0.3, col="black", col.axis="black", col.lab="black", col.main="black")
    ylimSL <- range(c(sapply(ms, function(m) range(m[,,1])), serviceLevels))
    xlimC <- range(sapply(ms, function(m) range(m[,,2]))); ylimC <- range(sapply(ms, function(m) range(m[,,3])))
    for(p in c("ic", "validation")){
        m <- ms[[p]]; mn <- dimnames(m)[[1]]
        col <- combColours[mn]; lty <- combLty[mn]; lwd <- combLwd[mn]
        plot(serviceLevels, m[1,,1], ylim=ylimSL, xlim=c(0.9,1), xlab="Target SL", ylab="Achieved SL",
             type="n", main=paste0(shortLab[p], ": service level"))
        grid(col="grey85"); abline(a=0, b=1, col="grey60", lty=3)
        for(i in seq_along(mn)){ lines(serviceLevels, m[i,,1], col=col[i], lty=lty[i], lwd=lwd[i])
            points(serviceLevels, m[i,,1], pch=0:2, col=col[i], cex=0.8) }
        plot(m[1,,2], m[1,,3], xlim=xlimC, ylim=ylimC, xlab="Scaled lost sales", ylab="Scaled unsold places",
             type="n", main=paste0(shortLab[p], ": scaled capacity"))
        grid(col="grey85")
        for(i in seq_along(mn)){ lines(m[i,,2], m[i,,3], col=col[i], lty=lty[i], lwd=lwd[i])
            points(m[i,,2], m[i,,3], pch=0:2, col=col[i], cex=0.8) }
    }
    par(mar=c(0,0,0,0)); plot.new()
    # Drawn at 5.6in for about 75% of the text width (10pt prints close to \footnotesize).
    # 10 methods + 2 blanks fill columns 1-3, so the SL symbols form column 4
    # Columns (filled by column): unpooled combinations | pooled combinations (same row = same colour) |
    # selections | service levels
    labs <- c(allM, "", "", paste0("SL = ", fmt(serviceLevels, 2)), "")
    legend("center", ncol=4, bty="n", cex=1, legend=labs, text.col="black",
           col=c(combColours, NA, NA, rep("black", 3), NA), lty=c(combLty, NA, NA, rep(NA, 3), NA),
           lwd=c(combLwd, NA, NA, rep(NA, 3), NA), pch=c(rep(NA, length(allM)), NA, NA, 0:2, NA),
           x.intersp=0.3, seg.len=1.7, text.width=sapply(split(strwidth(labs), rep(1:4, each=4)), max) + 0.5*strwidth("m"))   # per-column widths
    invisible(dev.off())
}
# PDF only; CAP_PNG=1 also writes a PNG preview
for(ext in c("pdf", if(Sys.getenv("CAP_PNG")=="1") "png")) plotCapacityCombined(caps, figurePath(paste0("validation-capacity-combined", tag, ".", ext)))

#### Standard errors of the combined table ####
# Same layout as the combined table; standard error of the mean over series (sd / sqrt(N)), no bold.
seOf <- function(cp) apply(cp, c(2,3,4), sd) / sqrt(dim(cp)[1])
sV <- seOf(caps$validation); sI <- seOf(caps$ic)
txt <- fmt(rbind(flat(sV, unp), flat(sI, poolI), flat(sV, poolV)))
best <- matrix(FALSE, nrow(txt), ncol(txt))
cap <- paste0("Standard errors of the capacity planning results of Table~\\ref{tab:capacity-combined", tag,
              "} (Eurostat, $\\alpha = 0.05$): standard deviation over the ", dim(caps$validation)[1],
              " series divided by the square root of the number of series.")
L <- c("\\begin{table}[!htbp]\\footnotesize", "\\centering", paste0("\\caption{", cap, "}"),
       paste0("\\label{tab:capacity-combined-se", tag, "}"), "\\begin{tabular}{lccccccccc}", "\\toprule",
       " & \\multicolumn{3}{c}{Achieved service level} & \\multicolumn{3}{c}{Scaled lost sales} & \\multicolumn{3}{c}{Scaled unsold places} \\\\",
       "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
       paste0("Target & ", paste(rep(fmt(serviceLevels,2),3), collapse=" & "), " \\\\"))
i <- 0
for(g in groups){
    L <- c(L, "\\midrule", paste0("\\multicolumn{10}{l}{", g[[1]], "} \\\\"))
    for(r in g[[2]]){ i <- i+1; L <- c(L, paste0("\\quad ", r, " & ", paste(txt[i,], collapse=" & "), " \\\\")) }
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), tablePath(paste0("validation-capacity-combined-se", tag, ".tex")))
cap <- paste0("Standard errors of the capacity planning results (Eurostat, alpha = 0.05): standard deviation over the ",
              dim(caps$validation)[1], " series divided by the square root of the number of series.")
for(ext in "pdf") drawTable(tablePath(paste0("validation-capacity-combined-se", tag, ".", ext)))
