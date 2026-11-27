#### data/prepare-eurostat.R -- Eurostat tourism data (tour_occ_nim) ####
# What:    Monthly nights spent at tourist accommodation establishments (unit = NR, number of
#          nights) by country of residence (c_resid), accommodation type (nace_r2) and country (geo).
#          Supranational aggregates, incomplete series, series with zeros and duplicated series
#          are removed; the common window is 2012-01..2026-05 (357 series x 173 months).
# Inputs:  data/tour_occ_nim_NR_raw.csv (snapshot downloaded on 2026-10-13; downloaded from the
#          Eurostat SDMX API only if the file is missing -- a fresh download may differ, because
#          Eurostat revises and extends the data)
# Outputs: data/eurostatDataZoo.Rdata (eurostatDataZoo: zoo matrix 173 x 357; eurostatMapping)
#          data/eurostat-series-ids.csv (series_id, c_resid, nace_r2, geo of the 357 series)
# Usage:   Rscript data/prepare-eurostat.R   (from the repository root)
source("R/paths.R")
library(data.table)
library(zoo)

rawFile <- dataPath("tour_occ_nim_NR_raw.csv")
# SDMX key order: freq.c_resid.unit.nace_r2.geo
if(!file.exists(rawFile)){
    download.file(paste0("https://ec.europa.eu/eurostat/api/dissemination/sdmx/2.1/data/",
                         "tour_occ_nim/M..NR..?format=SDMX-CSV&compressed=false"),
                  destfile=rawFile)
}

eurostat <- fread(rawFile)
# Only the number of nights
eurostat <- eurostat[unit=="NR"]

# 1. Drop supranational aggregates (EU25, EU27_2007, EU27_2020, EU28)
eurostat <- eurostat[!grepl("^EU", geo)]

# 2. Series ID and mapping
eurostat[, series_id := paste(c_resid, nace_r2, geo, sep="|")]
mapping <- unique(eurostat[, .(series_id, c_resid, nace_r2, geo)])
setkey(mapping, series_id)

# 3. Wide table: rows = TIME_PERIOD, columns = series
eurostatData <- dcast(eurostat, TIME_PERIOD ~ series_id, value.var="OBS_VALUE")
stopifnot(!anyDuplicated(eurostat[, .(series_id, TIME_PERIOD)]))
setorder(eurostatData, TIME_PERIOD)

# 4. Common window: 2012-01 to 2026-05 maximises the number of complete, zero-free series
#    of common length (357 series x 173 months in the 2026-10-13 snapshot)
windowStart <- "2012-01"
windowEnd <- "2026-05"
eurostatData <- eurostatData[TIME_PERIOD>=windowStart & TIME_PERIOD<=windowEnd]

# 5. Filters
series <- names(eurostatData)[-1]
# Missing values
keepNA <- sapply(eurostatData[, ..series], function(x) !anyNA(x))
# Any zero (multiplicative models are inadmissible on zeros)
keepZero <- sapply(eurostatData[, ..series], function(x) !any(x==0, na.rm=TRUE))
# Duplicated series (identical values over the window), keeping the first occurrence
keepDup <- !duplicated(lapply(eurostatData[, ..series], as.numeric))
cat("Series:", length(series),
    "| with NAs:", sum(!keepNA),
    "| complete but with zeros:", sum(keepNA & !keepZero),
    "| complete, zero-free duplicates:", sum(keepNA & keepZero & !keepDup), "\n")
series <- series[keepNA & keepZero & keepDup]
eurostatData <- eurostatData[, c("TIME_PERIOD", series), with=FALSE]
cat("Retained:", length(series), "series x", nrow(eurostatData), "months\n")

# 6. Save
eurostatDataZoo <- zoo(as.matrix(eurostatData[,-1]), order.by=as.yearmon(eurostatData[[1]]))
eurostatMapping <- mapping[series]
save(eurostatDataZoo, eurostatMapping, file=dataPath("eurostatDataZoo.Rdata"))
fwrite(eurostatMapping, dataPath("eurostat-series-ids.csv"))
