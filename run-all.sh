#!/usr/bin/env bash
# Reproduces all results, tables and figures of the paper from the processed data in data/.
# Run from anywhere:  bash run-all.sh
#
# Environment variables:
#   NCORES=<workers>     parallel workers of the fitting scripts (default detectCores()-2, at most 30)
#   MAIN_CORRECTION=none|hac|sk   pooling test of the main results (default none: plain Nemenyi test)
#   RUN_DATA=1           also rebuild data/*.Rdata from the raw Eurostat snapshot and the Tcomp package
#   RUN_SIMULATION=1     also run the Monte Carlo study of the Supplementary Material (about 30 min)
#
# Approximate run times with 30 workers (AMD Ryzen 9 3950X, 16 cores / 32 threads): about 20 min
# without the simulation, about 50 min with it. Peak use: NCORES worker processes plus one parent.
set -euo pipefail
cd "$(dirname "$0")"

# One BLAS/OpenMP thread per worker; must be set before R starts (the fitting scripts check it)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MAIN_CORRECTION=${MAIN_CORRECTION:-none}

if [ "${RUN_DATA:-0}" = "1" ]; then
    Rscript data/prepare-eurostat.R                                   # < 1 min
    Rscript data/prepare-tourism.R                                    # < 1 min
fi

# 01 Forecast accuracy: plain Nemenyi pools (main results) and HAC-corrected pools (robustness)
POOL_CORRECTION=hac  Rscript experiments/01-accuracy/01-fit-models.R  # about 2.5 min
POOL_CORRECTION=none Rscript experiments/01-accuracy/01-fit-models.R  # about 2.5 min
Rscript experiments/01-accuracy/02-metrics.R                          # 1-2 min

# 02 Theory check (response letter only)
Rscript experiments/02-theory-check/01-theory-check.R                 # about 2 min
Rscript experiments/02-theory-check/02-theory-check-baserate.R        # < 1 min

# 03 Dependence corrections: sk-corrected pools and comparison of plain, hac and sk
Rscript experiments/03-dependence-corrections/01-sk-correction.R      # about 3 min
Rscript experiments/03-dependence-corrections/02-sk-compare.R         # < 1 min

# 04 Significance level of the pooling test (Figures 5 and 6)
Rscript experiments/04-significance-level/01-alpha-path.R             # about 3 min
Rscript experiments/04-significance-level/02-alpha-path-logit.R       # about 2-5 min, single core
Rscript experiments/04-significance-level/03-full-pool-alpha.R        # < 1 min

# 05 Pool sizes and IC weights (Table 3); refits the models only if its .Rdata is missing
Rscript experiments/05-pool-statistics/pool-stats.R                   # < 1 min (refit about 2 min)

# 06 Capacity planning (Table 6, Figure 7)
Rscript experiments/06-capacity-planning/capacity-planning.R          # < 1 min

# 07 Monte Carlo study of the Supplementary Material (optional)
if [ "${RUN_SIMULATION:-0}" = "1" ]; then
    Rscript experiments/07-simulation/01-simulation.R                 # about 25 min
    Rscript experiments/03-dependence-corrections/03-hac-bandwidth.R size   # about 2 min; needs 07 Part A
    Rscript experiments/07-simulation/02-supplement-tables.R          # < 1 min
fi

# 08 Statistics used only in the response to the reviewers (console output)
Rscript experiments/08-response-letter/variability.R                  # < 1 min

# 09 Tables and figures of the paper
Rscript experiments/09-tables-figures/01-tables-figures.R              # < 1 min
Rscript experiments/09-tables-figures/02-nemenyi-figure.R             # < 1 min
