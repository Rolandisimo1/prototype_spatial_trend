#!/usr/bin/env bash
#SBATCH --job-name=camanch
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --output=/home/rwkays/isdm/sim_camanch/logs/grid_%x_%A_%a.log
# -----------------------------------------------------------------------------
# Camera-anchored regional validation, full grid (01l_run_camanch_regional.R):
# 4 scenarios x 1,000/3,000/9,000 cameras x 5k/20k/100k iNat x 20 reps = 720 fits,
# 900-cell grid, camera and iNat both on the last 5 years (Roland 2026-11-24).
# Each task runs ROWS_PER_TASK consecutive design rows; rows are sorted by camera
# level, so tasks 1-80 = 1,000 cameras, 81-160 = 3,000, 161-240 = 9,000, each
# submitted with its own wall (smoke 2061250: max 51 / 61 / 92 min per fit).
#   sbatch --job-name=camanch_c1k --array=1-80    --time=04:00:00 01l_camanch_sbatch.sh
#   sbatch --job-name=camanch_c3k --array=81-160  --time=04:30:00 01l_camanch_sbatch.sh
#   sbatch --job-name=camanch_c9k --array=161-240 --time=07:00:00 01l_camanch_sbatch.sh
# The driver skips rows already written, so resubmitting a task resumes it.
# Separate output directory and array from Tier 1. Peak memory in smoke 4.6 GB.
# -----------------------------------------------------------------------------
set -uo pipefail
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
DST="$PROJ/HPC/conda_envs/nimble_env"; export PATH="$DST/bin:$PATH"
cd "$PROJ/prototype_spatial_trend" || exit 2
export SIM_BASE=. N_REP=20 N_BURNIN=2000 N_ITER=8000 RANGE_CELLS=900 WINDOW_YEARS=5
export CAMANCH_OUTDIR="$PROJ/prototype_spatial_trend/camanch_out_900w5"
K=3; ROW_MAX=720
FIRST=$(( (SLURM_ARRAY_TASK_ID - 1) * K + 1 )); LAST=$(( SLURM_ARRAY_TASK_ID * K )); (( LAST > ROW_MAX )) && LAST=$ROW_MAX
echo "node $(hostname) task $SLURM_ARRAY_TASK_ID rows $FIRST-$LAST start $(date)"
FAIL=0
for ROW in $(seq "$FIRST" "$LAST"); do
  Rscript 01l_run_camanch_regional.R "$ROW"; RC=$?; echo "row $ROW exit $RC $(date)"; (( RC != 0 )) && FAIL=1
done
echo "end $(date)"; exit $FAIL
