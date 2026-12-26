#!/usr/bin/env bash
# Reproduces all results, tables and figures of the paper from the processed data in data/.
# Run from anywhere:  bash run-all.sh
#
# Environment variables:
#   NCORES=<workers>     parallel workers of the fitting scripts (default detectCores()-2, at most 30)
#   MAIN_CORRECTION=none|hac   pooling test of the capacity-planning results (default none: plain Nemenyi test)
#   Run time with 30 workers: about 55 min, plus about 16 min with RUN_SIMULATION=1 (see README.md).
#   RUN_DATA=1           also rebuild data/*.Rdata from the raw Eurostat snapshot and the Tcomp package
#   RUN_SIMULATION=1     also run the Monte Carlo study of the Supplementary Material (Sections S1, S2)
#
# Each dataset is run twice: with pools from the rolling-origin validation MSE (POOL_METHOD=validation)
# and with pools from pAICc / qpAICc (POOL_METHOD=ic, output suffix -ic).
set -euo pipefail
cd "$(dirname "$0")"

# One BLAS/OpenMP thread per worker; must be set before R starts (the fitting scripts check it)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MAIN_CORRECTION=${MAIN_CORRECTION:-none}

if [ "${RUN_DATA:-0}" = "1" ]; then
    Rscript data/prepare-eurostat.R                                   # < 1 min
    Rscript data/prepare-tourism.R                                    # < 1 min
fi

# 01 Forecast accuracy: main results (eurostat, tourism, m3) and robustness (pre-COVID window, HAC test)
for method in validation ic; do
    POOL_METHOD=$method POOL_CORRECTION=none Rscript experiments/01-accuracy/01-fit-models.R \
        eurostat tourism m3 eurostatPreCOVID
    POOL_METHOD=$method POOL_CORRECTION=hac  Rscript experiments/01-accuracy/01-fit-models.R eurostat
done
Rscript experiments/01-accuracy/02-metrics.R

# 06 Capacity planning (Section 6)
Rscript experiments/06-capacity-planning/capacity-planning.R

# 09 Tables and figures of the paper and the Supplementary Material
Rscript experiments/09-tables-figures/01-tables-figures.R             # Tables 3-5, B.7, S6, S7
Rscript experiments/09-tables-figures/02-pool-sensitivity.R eurostat  # sensitivity to the test level
Rscript experiments/09-tables-figures/03-relative-tables.R            # Tables S8-S11

# 07 Monte Carlo study of the Supplementary Material (optional)
if [ "${RUN_SIMULATION:-0}" = "1" ]; then
    Rscript experiments/07-simulation/01-simulation.R                       # Part A (size) and Part B (known DGPs)
    Rscript experiments/03-dependence-corrections/03-hac-bandwidth.R size real   # needs Part A and results-eurostat-ic-hac
    Rscript experiments/07-simulation/02-supplement-tables.R                # Tables S1-S5
fi
