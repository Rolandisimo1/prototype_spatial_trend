#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/compile_%j.log
set -euo pipefail; source $HOME/isdm/stream_sims/hpc/env_tmb.sh
Rscript $SS_DIR/R/compile_tmb.R
