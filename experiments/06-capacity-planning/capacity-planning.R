#### capacity-planning.R -- capacity planning across model families (Section 6) ####
# What:    One-step-ahead capacity = point forecast + empirical quantile of the in-sample one-step
#          residuals of each combination (service levels 0.90, 0.95, 0.99), for the seven methods of
#          the cross-family experiment (alpha = 0.05 pools). Per series: achieved service level, lost
#          sales and unsold places scaled by the in-sample mean absolute first difference.
# Inputs:  results/01-accuracy/results-eurostat<suffix>.Rdata (from experiments/01-accuracy/01-fit-models.R)
# Outputs: results/tables/revision-capacity.tex    (tab:capacity)
#          results/figures/revision-capacity.pdf   (fig:CompetitionCapacity)
# Usage:   Rscript experiments/06-capacity-planning/capacity-planning.R   (from the repository root)
#          MAIN_CORRECTION=none|hac|sk selects the pooling test (default none: plain Nemenyi test).
source("R/paths.R")
suppressMessages(library(greybox))
source("R/pooling-functions.R")
source("R/table-functions.R")

#### Capacity planning ####
serviceLevels <- c(0.90, 0.95, 0.99)
capacityArray <- function(d, ex){
    load(resultsPath(paste0("results-", d, ".Rdata")))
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
plotCapacity <- function(cap, file){
    m <- apply(cap, c(2,3,4), mean)
    nMethods <- length(methodsNames)
    colours <- palette.colors(nMethods, "Okabe-Ito")
    pdf(file, width=8, height=5)
    layout(matrix(c(1,2,3,2),2,2), widths=c(0.5,0.5), heights=c(0.85,0.15))
    par(mar=c(5,4,4,1))
    plot(serviceLevels, m[1,,1], ylim=range(c(m[,,1], serviceLevels)), xlim=c(0.9,1),
         xlab="Target SL", ylab="Achieved SL", type="n", main="Service level")
    grid(col="grey")
    abline(a=0, b=1, col="grey", lty=2)
    for(i in 1:nMethods){
        lines(serviceLevels, m[i,,1], col=colours[i], lty=i, lwd=2)
        points(serviceLevels, m[i,,1], pch=0:2, col=colours[i])
    }
    par(mar=c(0,0.2,0,0.2))
    plot(0, 0, axes=FALSE, col="white")
    legend("left", legend=methodsNames, col=colours, lty=1:nMethods, lwd=2, ncol=3)
    legend("right", legend=paste0("SL=", serviceLevels), pch=0:2, lwd=1)
    par(mar=c(5,4,4,1))
    plot(m[1,,2], m[1,,3], xlim=range(m[,,2]), ylim=range(m[,,3]),
         xlab="Scaled lost sales", ylab="Scaled unsold places", type="n", main="Scaled capacity")
    grid(col="grey")
    for(i in 1:nMethods){
        lines(m[i,,2], m[i,,3], col=colours[i], lty=i, lwd=2)
        points(m[i,,2], m[i,,3], pch=0:2, col=colours[i])
    }
    dev.off()
}

#### Produce the table and the figure ####
mainCorrection <- Sys.getenv("MAIN_CORRECTION", "none")
suffixes <- c(none="", hac="-hac", sk="-sk")
stopifnot(mainCorrection %in% names(suffixes))
main <- paste0("eurostat", suffixes[mainCorrection])
capCross <- capacityArray(main, "Cross")
writeCapacityTable(capCross, tablePath("revision-capacity.tex"),
                   "Capacity planning across model families (Eurostat): mean over series (standard error in parentheses).",
                   "tab:capacity")
plotCapacity(capCross, figurePath("revision-capacity.pdf"))
