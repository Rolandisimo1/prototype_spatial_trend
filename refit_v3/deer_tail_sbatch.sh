#!/usr/bin/env bash
#SBATCH --job-name=deer_tail
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/share/rwkays/rwkays/refit_v3/logs/deer_tail_%j.log
# Deer abundance tail (Roland 2026-12-07): sites with fitted lambda > THR. ENV: RUN (token), RUN_ROOT, OUT_DIR, THR.
set -euo pipefail
export PATH="/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/HPC/conda_envs/plotting_env/bin:$PATH"
export OMP_NUM_THREADS=1
echo "$RUN $(hostname) $(date)"
Rscript /home/rwkays/isdm/refit_v3/deer_tail_sites.R $RUN ${THR:-100}
