#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/share/rwkays/rwkays/refit_v3/logs/fitted_lambda_%A_%a.log
# REFIT v3 pilot summary: fitted per-site lambda percentiles (truth-tail check), one task per run; list in fitted_lambda_runs.txt
set -euo pipefail
export PATH="/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/HPC/conda_envs/plotting_env/bin:$PATH"
export OMP_NUM_THREADS=1
RUN=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/rwkays/isdm/refit_v3/fitted_lambda_runs.txt)
echo "task $SLURM_ARRAY_TASK_ID $RUN $(hostname) $(date)"
Rscript /home/rwkays/isdm/refit_v3/fitted_lambda_pct.R $RUN
