#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --mem=40G
#SBATCH --time=06:00:00
#SBATCH --output=/share/rwkays/rwkays/refit_v4/logs/pilot_summary_v4_%A_%a.log
# v4 pilot summary (2026-12-07): pilot_summary.R on finished HPC_v4 runs; one task per line of pilot_runs_v4.txt
set -euo pipefail
export PATH="/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/HPC/conda_envs/plotting_env/bin:$PATH"
export OMP_NUM_THREADS=1 RUN_ROOT=/share/rwkays/rwkays/refit_v4/HPC_v4 SUMMARY_DIR=/share/rwkays/rwkays/refit_v4/pilot_summary_v4 MIN_CHAINS=11
RUN=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/rwkays/isdm/refit_v3/pilot_runs_v4.txt)
echo "task $SLURM_ARRAY_TASK_ID $RUN $(hostname) $(date)"
Rscript /home/rwkays/isdm/refit_v3/pilot_summary.R $RUN
