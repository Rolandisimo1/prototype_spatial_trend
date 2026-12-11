#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/compare_%j.log
# Stage 2 comparison 2: TMB mirror vs NIMBLE posterior SD on identical data (reads the NIMBLE rows on rsstu)
set -euo pipefail; source $HOME/isdm/stream_sims/hpc/env_tmb.sh
Rscript $SS_DIR/R/compare_mirror.R /share/rwkays/rwkays/stream_sims/out/mirror /share/rwkays/rwkays/stream_sims/out/mirror_compare.csv
