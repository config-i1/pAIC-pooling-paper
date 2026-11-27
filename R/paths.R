#### paths.R -- file locations of the repository layout ####
# What:    All scripts are run from the repository root (the folder containing README.md) and
#          refer to files only through these helpers, so the layout is defined in one place:
#            dataPath("x")     -> data/x
#            resultsPath("x")  -> results/<experiment>/x (subfolder chosen from the file name)
#            tablePath("x")    -> results/tables/x
#            figurePath("x")   -> results/figures/x
#          The parent folder of the returned path is created if it does not exist.
# Usage:   source("R/paths.R")   (every script does this first; R/pooling-functions.R sources it too)
if(!file.exists("R/paths.R")){
    stop("Run the scripts from the repository root (the folder that contains README.md).")
}

# Results subfolder of each experiment, chosen by the file name (first match wins)
resultsFolders <- c(
    "simulation"                        = "07-simulation",
    "^hac-bandwidth-"                   = "03-dependence-corrections",
    "^sk-|-sk\\.(Rdata|txt)$"           = "03-dependence-corrections",
    "^alpha-|^full-pool-alpha"          = "04-significance-level",
    "^pool-stats"                       = "05-pool-statistics",
    "^theoryCheck|^theory-check"        = "02-theory-check",
    "^(results|metrics|summary)-"       = "01-accuracy"
)

repoPath <- function(...){
    path <- file.path(...)
    dir.create(dirname(path), showWarnings=FALSE, recursive=TRUE)
    path
}
dataPath <- function(file) repoPath("data", file)
tablePath <- function(file) repoPath("results", "tables", file)
figurePath <- function(file) repoPath("results", "figures", file)
resultsPath <- function(file){
    hit <- which(vapply(names(resultsFolders), grepl, logical(1), x=file))
    if(length(hit)==0){
        stop("No results folder is defined for '", file, "' (see resultsFolders in R/paths.R).")
    }
    repoPath("results", resultsFolders[hit[1]], file)
}
