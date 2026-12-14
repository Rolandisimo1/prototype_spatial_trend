#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --mem=40G
#SBATCH --time=06:00:00
#SBATCH --output=/share/rwkays/rwkays/refit_v3/logs/pilot_summary_%A_%a.log
# REFIT v3 pilot summary: one task per run (16 = 4 species x versions a, b, c, camonly); list in pilot_runs.txt
set -euo pipefail
export PATH="/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/HPC/conda_envs/plotting_env/bin:$PATH"
export OMP_NUM_THREADS=1
RUN=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/rwkays/isdm/refit_v3/pilot_runs.txt)
echo "task $SLURM_ARRAY_TASK_ID $RUN $(hostname) $(date)"
Rscript /home/rwkays/isdm/refit_v3/pilot_summary.R $RUN
