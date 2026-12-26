#### experiments/09-tables-figures/03-relative-tables.R -- supplementary relative RMSSE tables ####
# Supplements the combined tables of 01-tables-figures.R with comparisons against three benchmarks:
# IC Selection, Val Selection and the Mean combination of all models.
#   Rel : geometric mean over series of RMSSE(method) / RMSSE(benchmark) (AvgRelRMSSE); < 1 is better
#   Win : % of series where the method has a lower RMSSE than the benchmark (ties count one half)
# Same rows as the combined tables (unpooled, pAICc/qpAICc pools, validation pools, alpha = 0.05),
# the three experiments (ETS, ARIMA, across families) as row panels, and the benchmarks as columns.
# One table per dataset and one for all series collated (stacked per series, computed on the stack).
# Sources: results/01-accuracy/metrics-<d>[-ic].Rdata
# Outputs: results/tables/validation-relative-<d>.tex and .pdf, <d> in eurostat, tourism, m3, all
# Usage (from the project root): Rscript experiments/09-tables-figures/03-relative-tables.R
suppressMessages(source("R/pooling-functions.R"))
alpha <- "0.05"; mt <- "RMSSE"
loadM <- function(f){ e <- new.env(); load(resultsPath(f), e); e }
# Stack the per-series RMSSE arrays (series x methods x experiments x alphas) of several datasets
stackA <- function(arrs) array(unlist(lapply(seq_len(prod(dim(arrs[[1]])[-1])), function(j)
    unlist(lapply(arrs, function(a) matrix(a, nrow(a))[, j])))),
    c(sum(sapply(arrs, nrow)), dim(arrs[[1]])[-1]), dimnames=c(list(NULL), dimnames(arrs[[1]])[-1]))
dsets <- list(
  eurostat = list(label="the 357 Eurostat series", d="eurostat"),
  tourism  = list(label="the 305 tourism monthly series", d="tourism"),
  m3       = list(label="the 1428 M3 monthly series", d="m3"),
  all      = list(label="all 2090 series (Eurostat, tourism and M3 collated)", d=c("eurostat","tourism","m3")))
fams <- c(ETS="ETS", ARIMA="ARIMA", Cross="Across families")
unpooled <- c("IC Selection","IC Weights","Val Selection","Val Weights","Mean","Median")
groups <- list(list(label="Unpooled", src="v", m=unpooled),
               list(label="Pools from pAICc / qpAICc", src="p", m=c("Pool Mean","Pool Median","Pool IC Weights")),
               list(label="Pools from validation MSE", src="v", m=c("Pool Mean","Pool Median","Pool IC Weights","Pool Val Weights")))
bench <- c("IC Selection","Val Selection","Mean")
rowLab <- unlist(lapply(groups, `[[`, "m")); nr <- length(rowLab)
src <- rep(sapply(groups, `[[`, "src"), sapply(groups, function(g) length(g$m)))
grpOf <- rep(seq_along(groups), sapply(groups, function(g) length(g$m)))
fmt <- function(x, d=3) ifelse(is.na(x), "--", formatC(x, format="f", digits=d))

makeTable <- function(tag, ds){
v <- stackA(lapply(ds$d, function(d) loadM(paste0("metrics-", d, ".Rdata"))[[mt]]))
p <- stackA(lapply(ds$d, function(d) loadM(paste0("metrics-", d, "-ic.Rdata"))[[mt]]))
N <- dim(v)[1]
cols <- as.vector(t(outer(bench, c("Rel","Win"), paste)))
tab <- array(NA, c(nr, length(cols), length(fams)), dimnames=list(NULL, cols, names(fams)))
for(ex in names(fams)){
  M <- sapply(seq_len(nr), function(i) list(v=v, p=p)[[src[i]]][, rowLab[i], ex, alpha])
  for(b in bench){
    B <- v[, b, ex, alpha]; self <- grpOf==1 & rowLab==b
    tab[!self, paste(b,"Rel"), ex] <- exp(colMeans(log(M[, !self, drop=FALSE] / B)))
    tab[!self, paste(b,"Win"), ex] <- 100*colMeans((M[, !self, drop=FALSE] < B) + 0.5*(M[, !self, drop=FALSE] == B))
  }
}
cell <- function(i, cl, ex){
  x <- tab[, cl, ex]; d <- ifelse(grepl("Win", cl), 1, 3)
  best <- if(grepl("Win", cl)) max(x, na.rm=TRUE) else min(x, na.rm=TRUE)
  list(txt=fmt(x[i], d), bold=!is.na(x[i]) && fmt(x[i], d)==fmt(best, d))
}
capTxt <- sprintf("Relative RMSSE and win rates on %s, against IC Selection, Val Selection and the Mean of all models. Rel: geometric mean over series of the ratio of RMSSE to that of the benchmark (below 1 is better). Win: %% of series with a lower RMSSE than the benchmark (ties count one half). Bold: best per column and experiment.", ds$label)

## LaTeX
tex <- c("\\begin{table}[!ht]\\centering\\footnotesize", paste0("\\caption{", capTxt, "}"),
  paste0("\\label{tab:validationRelative-", tag, "}"),
  "\\begin{tabular}{l*{3}{rr}}\\toprule",
  paste0(" & ", paste0("\\multicolumn{2}{c}{vs ", bench, "}", collapse=" & "), " \\\\"),
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
  paste0("Method & ", paste(rep(c("Rel","Win (\\%)"), 3), collapse=" & "), " \\\\"))
for(ex in names(fams)){
  tex <- c(tex, "\\midrule", paste0("\\multicolumn{7}{c}{", fams[ex], "} \\\\ \\midrule"))
  for(g in seq_along(groups)){
    if(g > 1) tex <- c(tex, "\\midrule")
    tex <- c(tex, paste0("\\multicolumn{7}{l}{\\textit{", groups[[g]]$label, "}} \\\\"))
    for(i in which(grpOf==g)){
      cells <- sapply(cols, function(cl){ cc <- cell(i, cl, ex); if(cc$bold) paste0("\\textbf{", cc$txt, "}") else cc$txt })
      tex <- c(tex, paste0("\\quad ", rowLab[i], " & ", paste(cells, collapse=" & "), " \\\\"))
    }
  }
}
writeLines(c(tex, "\\bottomrule\\end{tabular}\\end{table}"), tablePath(paste0("validation-relative-", tag, ".tex")))

## PDF preview (base R, no LaTeX needed)
for(dev in "pdf"){
W <- 7.5; H <- 11.5
f <- tablePath(paste0("validation-relative-", tag, ".", dev))
if(dev=="pdf") pdf(f, width=W, height=H, family="Helvetica") else png(f, width=W, height=H, units="in", res=150)
par(mar=c(0,0,0,0)); plot.new()
x0 <- 0.30; w <- (0.99 - x0)/6; xs <- x0 + w*(1:6 - 0.5); dy <- 0.0181; y <- 0.985
for(l in strwrap(gsub("\\$\\\\alpha=0.05\\$", "alpha = 0.05", gsub("\\\\%", "%", capTxt)), 120)){ text(0.01, y, l, adj=0, cex=0.62); y <- y - dy*0.75 }
y <- y - dy*0.2; segments(0.01, y, 0.99, y, lwd=1.2); y <- y - dy*0.8
for(k in 1:3){ text(x0 + w*(2*k-1), y, paste("vs", bench[k]), cex=0.72)
  segments(x0 + w*(2*k-2) + w*0.1, y - dy*0.45, x0 + w*2*k - w*0.1, y - dy*0.45, lwd=0.6) }
y <- y - dy; text(0.01, y, "Method", adj=0, cex=0.7); text(xs, y, rep(c("Rel","Win (%)"), 3), cex=0.7)
for(ex in names(fams)){
  y <- y - dy*0.6; segments(0.01, y, 0.99, y, lwd=0.6); y <- y - dy*0.7
  text(0.5, y, fams[ex], cex=0.75); y <- y - dy*0.55; segments(0.01, y, 0.99, y, lwd=0.6); y <- y - dy*0.75
  for(g in seq_along(groups)){
    if(g > 1){ y <- y + dy*0.35; segments(0.01, y, 0.99, y, lwd=0.4); y <- y - dy*0.45 }
    text(0.01, y, groups[[g]]$label, adj=0, font=3, cex=0.68); y <- y - dy*0.85
    for(i in which(grpOf==g)){
      text(0.025, y, rowLab[i], adj=0, cex=0.68)
      for(j in seq_along(cols)){ cc <- cell(i, cols[j], ex); text(xs[j], y, cc$txt, cex=0.68, font=ifelse(cc$bold, 2, 1)) }
      y <- y - dy*0.8
    }
  }
  y <- y + dy*0.2
}
segments(0.01, y, 0.99, y, lwd=1.2)
invisible(dev.off())
}
cat(tag, ": N =", N, " last y:", round(y, 3), "\n")
invisible(tab)
}
tabs <- lapply(setNames(names(dsets), names(dsets)), function(tag) makeTable(tag, dsets[[tag]]))
invisible(tabs); for(t in names(tabs)) { cat("\n==", t, "\n"); for(ex in names(fams)) { x <- tabs[[t]][,,ex]; rownames(x) <- paste(substr(c("U","P","V")[grpOf],1,1), rowLab); cat(ex, "\n"); print(round(x, 3)) } }
