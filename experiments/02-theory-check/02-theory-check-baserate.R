#### experiments/02-theory-check/02-theory-check-baserate.R -- the theory check of Section 5.8 against its base rate ####
# What:    Re-scores the in-sample pooling condition D_in > 0 (experiments/02-theory-check/01-theory-check.R) as a classifier
#          of the hold-out outcome D_out > 0 (Pool beats the full combination), against the naive
#          rule "always predict a gain". Per dataset, experiment and operator: n, base rate,
#          share predicted gain, agreement, Cohen's kappa, confusion matrix, sensitivity and
#          precision for losses, AUC of D_in for gain vs loss, Spearman(D_in, D_out) overall,
#          among the hold-out winners and among the losers, and Spearman(r_in, D_out) as a
#          one-ingredient benchmark. Also a calibration table (hold-out outcome by quintile of
#          D_in) and an honest threshold test: a threshold on D_in chosen by Youden's J on a random
#          half of the series and scored on the other half (200 splits).
#          Sign of D_out: MSE_F - MSE_S = (1-Omega) * D * MSE_S, so D_out > 0 iff the pool wins.
# Inputs:  results/02-theory-check/theoryCheck-<dataset><suffix>.Rdata (from experiments/02-theory-check/01-theory-check.R)
# Outputs: results/02-theory-check/theoryCheckBaserate.Rdata (data frames `scores`, `calibration`, `thresholds`)
#          and a printed summary
# Usage:   [MAIN_CORRECTION=none|hac] Rscript experiments/02-theory-check/02-theory-check-baserate.R   (from the repository root)
source("R/paths.R")

mainCorrection <- Sys.getenv("MAIN_CORRECTION", "none")
suffixes <- c(none="", hac="-hac")
stopifnot(mainCorrection %in% names(suffixes))
suffix <- suffixes[[mainCorrection]]
datasets <- c("eurostat", "eurostatPreCOVID", "tourism")
experiments <- c("ETS", "ARIMA", "Cross")
operators <- c("Mean", "ICWeights")
nSplits <- 200
set.seed(41)

# Kappa of two logical vectors
kappa <- function(pred, act){
    po <- mean(pred==act)
    pe <- mean(pred)*mean(act) + mean(!pred)*mean(!act)
    if(pe==1) return(NA_real_)
    (po-pe)/(1-pe)
}
# AUC of score for the positive class (Mann-Whitney)
auc <- function(score, positive){
    n1 <- sum(positive); n0 <- sum(!positive)
    if(n1==0 || n0==0) return(NA_real_)
    (sum(rank(score)[positive]) - n1*(n1+1)/2)/(n1*n0)
}
spearman <- function(x, y) if(length(x) > 2) cor(x, y, method="spearman") else NA_real_

# Classification scores of the rule "gain iff DIn > threshold"
classify <- function(DIn, DOut, threshold=0){
    pred <- DIn > threshold; act <- DOut > 0
    c(predicted=mean(pred), agree=mean(pred==act), kappa=kappa(pred, act),
      TP=sum(pred & act), FP=sum(pred & !act), FN=sum(!pred & act), TN=sum(!pred & !act),
      lossSens=if(any(!act)) sum(!pred & !act)/sum(!act) else NA,
      lossPrec=if(any(!pred)) sum(!pred & !act)/sum(!pred) else NA)
}

# Threshold maximising Youden's J (loss sensitivity + gain sensitivity - 1) among observed values
youden <- function(DIn, DOut){
    act <- DOut > 0
    # Without both outcomes in the training half, keep the theoretical threshold
    if(all(act) || !any(act)) return(0)
    cand <- c(-Inf, sort(unique(DIn)))
    J <- sapply(cand, function(t){pred <- DIn > t; mean(pred[act]) + mean(!pred[!act]) - 1})
    cand[which.max(J)]
}

scores <- calibration <- thresholds <- NULL
for(d in datasets){
    load(resultsPath(paste0("theoryCheck-", d, suffix, ".Rdata")))
    for(ex in experiments) for(op in operators){
        x <- check[check$experiment==ex & check$operator==op,]
        if(nrow(x)==0) next
        win <- x$DOut > 0
        scores <- rbind(scores, data.frame(dataset=d, experiment=ex, operator=op, n=nrow(x),
                                           baseRate=mean(win), t(classify(x$DIn, x$DOut)),
                                           auc=auc(x$DIn, win),
                                           spearman=spearman(x$DIn, x$DOut),
                                           spearmanWin=spearman(x$DIn[win], x$DOut[win]),
                                           spearmanLoss=spearman(x$DIn[!win], x$DOut[!win]),
                                           spearmanR=spearman(x$rIn, x$DOut)))
        if(op=="Mean"){
            # Calibration: hold-out outcome by quintile of DIn. (1-Omega)*D is the relative MSE
            # reduction of the pool over the Mean, (MSE_F - MSE_S)/MSE_S.
            q <- cut(x$DIn, quantile(x$DIn, 0:5/5), include.lowest=TRUE, labels=paste0("Q", 1:5))
            gain <- (1-x$Omega)*x$DOut
            calibration <- rbind(calibration, data.frame(dataset=d, experiment=ex, quintile=levels(q),
                medianDIn=as.numeric(tapply(x$DIn, q, median)),
                winRate=as.numeric(tapply(win, q, mean)),
                medianGain=as.numeric(tapply(gain, q, median)),
                meanGain=as.numeric(tapply(gain, q, mean))))
            # Honest threshold: chosen on half of the series, scored on the other half
            sp <- t(replicate(nSplits, {
                train <- sample(nrow(x), floor(nrow(x)/2))
                tHat <- youden(x$DIn[train], x$DOut[train])
                c(threshold=tHat, classify(x$DIn[-train], x$DOut[-train], tHat),
                  naive=mean(x$DOut[-train] > 0))
            }))
            sp[!is.finite(sp)] <- NA
            thresholds <- rbind(thresholds, data.frame(dataset=d, experiment=ex,
                                                       t(colMeans(sp, na.rm=TRUE))))
        }
    }
}
save(scores, calibration, thresholds, file=resultsPath("theoryCheckBaserate.Rdata"))

options(width=200)
cat("\n#### Classification of the hold-out sign by D_in > 0 ####\n")
print(scores, digits=2, row.names=FALSE)
cat("\n#### Calibration: Mean operator, by quintile of D_in (gain = relative MSE reduction) ####\n")
print(calibration, digits=2, row.names=FALSE)
cat("\n#### Threshold on D_in by Youden's J, half-split, test-half averages over", nSplits, "splits ####\n")
print(thresholds[, c("dataset", "experiment", "threshold", "predicted", "agree", "naive", "kappa",
                     "lossSens", "lossPrec")], digits=2, row.names=FALSE)
