#### experiments/09-tables-figures/01-tables-figures.R -- accuracy tables (Tables 3-5, B.7, S6, S7) ####
# RMSSE and SAME panels with the unpooled methods, the pAICc/qpAICc pools and the validation pools
# side by side for ETS, ARIMA and across families. Statistics: Mean, Median and two mean ranks.
# Each pooling experiment is ranked as its own comparison set, as in the paper:
#   Rank IC  : IC Selection, IC Weights, Mean, Median + the 3 pAICc/qpAICc pools      (k = 7)
#   Rank Val : the 6 unpooled methods (incl. Val Selection/Weights) + the 4 validation pools (k = 10)
# Each set has its own 5% Nemenyi critical distance (CD), given in the caption; shaded ranks are
# within one CD of the best rank of that column (its top group).
# One table per dataset (Eurostat, tourism, M3) and one for all series collated: the per-series
# errors of the three datasets are stacked and every statistic, rank and CD is computed on the
# stacked set (not averaged over the per-dataset results).
# Sources: results/01-accuracy/metrics-<d>.Rdata (validation pools) and
#          metrics-<d>-ic.Rdata (pAICc/qpAICc pools), both from experiments/01-accuracy.
#          The unpooled methods are taken from the validation run.
# Outputs: results/tables/validation-combined-<d>.tex and .pdf, <d> in eurostat, tourism, m3, all,
#          eurostatPreCOVID and eurostat-hac (the last two RMSSE only)
# Usage (from the project root): Rscript experiments/09-tables-figures/01-tables-figures.R
suppressMessages(source("R/pooling-functions.R"))
alpha <- "0.05"
metrics <- c("RMSSE","SAME")
loadM <- function(f){ e <- new.env(); load(resultsPath(f), e); e }
stackM <- function(envs) { out <- new.env()
  for(mt in metrics){ arrs <- lapply(envs, function(e) e[[mt]])
    out[[mt]] <- array(unlist(lapply(seq_len(prod(dim(arrs[[1]])[-1])), function(j)
      unlist(lapply(arrs, function(a) matrix(a, nrow(a))[, j])))),
      c(sum(sapply(arrs, nrow)), dim(arrs[[1]])[-1]), dimnames=c(list(NULL), dimnames(arrs[[1]])[-1])) }
  out }
dsets <- list(
  eurostat = list(label="the 357 Eurostat series", d="eurostat", val="25 rolling origins, 12-step MSE"),
  tourism  = list(label="the 305 tourism monthly series", d="tourism", val="25 rolling origins, 12-step MSE"),
  m3       = list(label="the 1428 M3 monthly series", d="m3", val="13 rolling origins, 12-step MSE"),
  all      = list(label="all 2090 series (Eurostat, tourism and M3 collated)", d=c("eurostat","tourism","m3"),
                  val="Eurostat and tourism 25, M3 13 rolling origins, 12-step MSE"),
  # Robustness (RMSSE only): pre-COVID window, and the HAC-adjusted Nemenyi test
  eurostatPreCOVID = list(label="the 357 Eurostat series, pre-COVID window (2012-2019)", d="eurostatPreCOVID",
                          val="25 rolling origins, 12-step MSE", metrics="RMSSE"),
  "eurostat-hac"   = list(label="the 357 Eurostat series, HAC-adjusted Nemenyi test", d="eurostat-hac",
                          dic="eurostat-ic-hac", val="25 rolling origins, 12-step MSE", metrics="RMSSE"))
fams <- c(ETS="ETS", ARIMA="ARIMA", Cross="Across families")
unpooled <- c("IC Selection","IC Weights","Val Selection","Val Weights","Mean","Median")
icPools  <- c("Pool Mean","Pool Median","Pool IC Weights")
valPools <- c("Pool Mean","Pool Median","Pool IC Weights","Pool Val Weights")
groups <- list(list(label="Unpooled", src="v", m=unpooled),
               list(label="Pools from pAICc / qpAICc", src="p", m=icPools),
               list(label="Pools from validation MSE", src="v", m=valPools))
makeTable <- function(tag, ds){
V <- lapply(ds$d, function(d) loadM(paste0("metrics-", d, ".Rdata")))
dic <- if(is.null(ds$dic)) paste0(ds$d, "-ic") else ds$dic
P <- lapply(dic, function(d) loadM(paste0("metrics-", d, ".Rdata")))
v <- if(length(V)==1) V[[1]] else stackM(V)
p <- if(length(P)==1) P[[1]] else stackM(P)
rowLab <- unlist(lapply(groups, `[[`, "m"))
nr <- length(rowLab); src <- rep(sapply(groups, `[[`, "src"), sapply(groups, function(g) length(g$m)))
grpOf <- rep(seq_along(groups), sapply(groups, function(g) length(g$m)))
sets <- list(IC = which(grpOf==2 | (grpOf==1 & !rowLab %in% c("Val Selection","Val Weights"))),
             Val = which(grpOf %in% c(1,3)))
stats <- c("Mean","Median","Rank IC","Rank Val")
metrics <- if(is.null(ds$metrics)) c("RMSSE","SAME") else ds$metrics
N <- dim(v$RMSSE)[1]
cdOf <- function(k) qtukey(0.95, k, Inf)/sqrt(2) * sqrt(k*(k+1)/(6*N))
CD <- sapply(sets, function(s) cdOf(length(s)))
tab <- array(NA, c(nr, length(stats), length(fams), length(metrics)), dimnames=list(rowLab, stats, names(fams), metrics))
top <- array(FALSE, c(nr, 2, length(fams), length(metrics)), dimnames=list(rowLab, names(sets), names(fams), metrics))
for(mt in metrics) for(ex in names(fams)){
  M <- sapply(seq_len(nr), function(i) list(v=v, p=p)[[src[i]]][[mt]][, rowLab[i], ex, alpha])
  tab[, "Mean", ex, mt] <- colMeans(M); tab[, "Median", ex, mt] <- apply(M, 2, median)
  for(s in names(sets)){ idx <- sets[[s]]
    r <- colMeans(t(apply(M[, idx], 1, rank)))
    tab[idx, paste("Rank", s), ex, mt] <- r
    top[idx, s, ex, mt] <- r <= min(r) + CD[s] }
}
fmt <<- function(x, d=3) ifelse(is.na(x), "--", formatC(x, format="f", digits=d))
isBest <- function(x, d) !is.na(x) & fmt(x, d) == fmt(min(x, na.rm=TRUE), d)
cell <- function(i, s, ex, mt){
  d <- ifelse(grepl("Rank", s), 2, 3); x <- tab[, s, ex, mt]
  list(txt=fmt(x[i], d), bold=isBest(x, d)[i],
       shade=grepl("Rank", s) && !is.na(x[i]) && top[i, sub("Rank ", "", s), ex, mt])
}
nc <- length(stats)*length(fams)
capCD <- sprintf("Nemenyi critical distances (alpha = 0.05): %s for Rank IC, %s for Rank Val.", fmt(CD["IC"],2), fmt(CD["Val"],2))

## LaTeX (shading needs \usepackage[table]{xcolor})
tex <- c("\\begin{table}[!ht]\\centering\\footnotesize",
  sprintf("\\caption{%s on %s. Pools formed by the Nemenyi test ($\\alpha=0.05$) on pAICc/qpAICc or on rolling-origin validation MSE (%s). Rank IC: mean rank among the 7 methods of the pAICc/qpAICc experiment; Rank Val: among the 10 methods of the validation experiment. Bold: best per column. Shaded: within the 5\\%% Nemenyi critical distance of the best rank (CD = %s for Rank IC, %s for Rank Val).}", paste(metrics, collapse=" and "), ds$label, ds$val, fmt(CD["IC"],2), fmt(CD["Val"],2)),
  paste0("\\label{tab:validationCombined-", tag, "}"),
  "\\begin{tabular}{l*{3}{rrrr}}\\toprule",
  paste0(" & ", paste0("\\multicolumn{4}{c}{", fams, "}", collapse=" & "), " \\\\"),
  "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-13}",
  paste0("Method & ", paste(rep(stats, 3), collapse=" & "), " \\\\"))
for(mt in metrics){
  tex <- c(tex, "\\midrule", paste0("\\multicolumn{", nc+1, "}{c}{", mt, "} \\\\ \\midrule"))
  for(g in seq_along(groups)){
    tex <- c(tex, paste0("\\multicolumn{", nc+1, "}{l}{\\textit{", groups[[g]]$label, "}} \\\\"))
    for(i in which(grpOf==g)){
      cells <- unlist(lapply(names(fams), function(ex) sapply(stats, function(s){
        cc <- cell(i, s, ex, mt); x <- cc$txt
        if(cc$bold) x <- paste0("\\textbf{", x, "}")
        if(cc$shade) x <- paste0("\\cellcolor{gray!20}", x)
        x })))
      tex <- c(tex, paste0("\\quad ", rowLab[i], " & ", paste(cells, collapse=" & "), " \\\\"))
    }
  }
}
tex <- c(tex, "\\bottomrule\\end{tabular}\\end{table}")
writeLines(tex, tablePath(paste0("validation-combined-", tag, ".tex")))

## PDF preview (base R, no LaTeX needed)
for(dev in "pdf"){
W <- 9.5; H <- ifelse(length(metrics)==2, 8.8, 5.0)
if(dev=="pdf") pdf(tablePath(paste0("validation-combined-", tag, ".pdf")), width=W, height=H, family="Helvetica") else png(tablePath(paste0("validation-combined-", tag, ".png")), width=W, height=H, units="in", res=150)
par(mar=c(0,0,0,0)); plot.new()
x0 <- 0.25; w <- (0.99 - x0)/nc; xs <- x0 + w*(seq_len(nc) - 0.5)
y <- 0.98; dy <- 0.0272*8.8/H
text(0.01, y, paste(paste(metrics, collapse=" and "), "on", ds$label, "- pAICc/qpAICc pools vs validation-MSE pools"), adj=0, cex=0.85)
y <- y - dy*0.9
text(0.01, y, paste0("Nemenyi test, alpha = 0.05; validation: ", ds$val, ". Rank IC: ranked among the 7 methods of the pAICc/qpAICc experiment;"), adj=0, cex=0.6)
y <- y - dy*0.6
text(0.01, y, "Rank Val: among the 10 methods of the validation experiment. Bold: best. Shaded: within one critical distance of the best rank.", adj=0, cex=0.6)
y <- y - dy*0.6
text(0.01, y, capCD, adj=0, cex=0.6)
y <- y - dy*0.7; segments(0.01, y, 0.99, y, lwd=1.2); y <- y - dy*0.7
for(kk in 1:3){ xc <- x0 + w*4*(kk-1); text(xc + w*2, y, fams[kk], cex=0.75)
  segments(xc + w*0.1, y - dy*0.4, xc + w*3.9, y - dy*0.4, lwd=0.6) }
y <- y - dy*0.9
text(0.01, y, "Method", adj=0, cex=0.7)
text(xs, y, rep(stats, 3), cex=0.7)
for(mt in metrics){
  y <- y - dy*0.6; segments(0.01, y, 0.99, y, lwd=0.6); y <- y - dy*0.7
  text(0.5, y, mt, cex=0.75); y <- y - dy*0.55
  segments(0.01, y, 0.99, y, lwd=0.6); y <- y - dy*0.7
  for(g in seq_along(groups)){
    text(0.01, y, groups[[g]]$label, adj=0, font=3, cex=0.7); y <- y - dy*0.9
    for(i in which(grpOf==g)){
      text(0.025, y, rowLab[i], adj=0, cex=0.7)
      j <- 0
      for(ex in names(fams)) for(s in stats){ j <- j + 1; cc <- cell(i, s, ex, mt)
        if(cc$shade) rect(xs[j]-w*0.45, y-dy*0.4, xs[j]+w*0.45, y+dy*0.4, col="grey85", border=NA)
        text(xs[j], y, cc$txt, cex=0.7, font=ifelse(cc$bold, 2, 1)) }
      y <- y - dy*0.8
    }
  }
  y <- y + dy*0.2
}
segments(0.01, y, 0.99, y, lwd=1.2)
invisible(dev.off())
}
cat(tag, ": N =", N, " CD =", round(CD, 3), " last y:", round(y, 3), "\n")
}
for(tag in names(dsets)) makeTable(tag, dsets[[tag]])
