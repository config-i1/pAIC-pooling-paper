#### data/prepare-tourism.R -- Tourism forecasting competition data ####
# What:    Monthly (and quarterly) series of the tourism forecasting competition
#          (Athanasopoulos et al., 2011) from the Tcomp package. As for the Eurostat data,
#          series with zeros (in- or out-of-sample) and duplicated series are dropped.
#          Only the 305 monthly series (h=24) are used in the paper.
# Inputs:  the Tcomp package
# Outputs: data/tourismData.Rdata (tourismMonthly: 305 series; tourismQuarterly: 415 series)
# Usage:   Rscript data/prepare-tourism.R   (from the repository root)
source("R/paths.R")
library(Tcomp)

prepareTourism <- function(period){
    tourismData <- Filter(function(s) s$period==period, tourism)
    nAll <- length(tourismData)
    keepZero <- sapply(tourismData, function(s) all(c(s$x, s$xx) > 0))
    keepDup <- !duplicated(lapply(tourismData, function(s) as.numeric(c(s$x, s$xx))))
    cat(period, ": series:", nAll, "| with zeros:", sum(!keepZero),
        "| zero-free duplicates:", sum(keepZero & !keepDup), "\n")
    tourismData <- tourismData[keepZero & keepDup]
    cat(period, ": retained:", length(tourismData), "| h:", unique(sapply(tourismData, "[[", "h")),
        "| in-sample length range:", range(sapply(tourismData, function(s) length(s$x))), "\n")
    return(tourismData)
}

tourismMonthly <- prepareTourism("MONTHLY")
tourismQuarterly <- prepareTourism("QUARTERLY")
save(tourismMonthly, tourismQuarterly, file=dataPath("tourismData.Rdata"))
