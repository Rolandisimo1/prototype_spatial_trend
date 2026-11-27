#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --output=/home/rwkays/isdm/sim_camanch/logs/gridv3_%x_%A_%a.log
# -----------------------------------------------------------------------------
# REFIT v3 camera-anchored regional grid rerun (Roland approved 2026-11-26): v3 inputs, shared year scale,
# same 720-row design and per-row seeds as camanch_out_900w5 (RUN_SEED + row_id), 900-cell grid, last 5 years.
#   Full grid, 8,000 iter:  ROW_FILE unset, rows (t-1)*K+1..t*K       -> camanch_out_v3_900w5
#   20,000-iter reruns:     N_ITER=20000 ROW_FILE=camanch_rows_it20k.txt -> camanch_out_v3_900w5_it20k
#     (all 240 1,000-camera rows + the 80 3,000-camera x 100,000-record rows; same row ids, so same seeds)
# The two run lengths write to separate dirs. The driver skips rows already written.
# -----------------------------------------------------------------------------
set -uo pipefail
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
DST="$PROJ/HPC/conda_envs/nimble_env"; export PATH="$DST/bin:$PATH"
cd "$PROJ/prototype_spatial_trend" || exit 2
NI=${N_ITER:-8000}
export SIM_INPUTS=prepped_sim_inputs_v3.RDS SIM_YEAR_SCALE=shared SIM_BASE=. N_REP=20 N_BURNIN=2000 N_ITER=$NI RANGE_CELLS=900 WINDOW_YEARS=5
if [ "$NI" = 8000 ]; then export CAMANCH_OUTDIR="$PROJ/prototype_spatial_trend/camanch_out_v3_900w5"
else export CAMANCH_OUTDIR="$PROJ/prototype_spatial_trend/camanch_out_v3_900w5_it$((NI/1000))k"; fi
K=${ROWS_PER_TASK:-3}
if [ -n "${ROW_FILE:-}" ]; then ROWS=$(sed -n "$(( (SLURM_ARRAY_TASK_ID - 1) * K + 1 )),$(( SLURM_ARRAY_TASK_ID * K ))p" "$ROW_FILE")
else F=$(( (SLURM_ARRAY_TASK_ID - 1) * K + 1 )); L=$(( SLURM_ARRAY_TASK_ID * K )); (( L > 720 )) && L=720; ROWS=$(seq $F $L); fi
echo "node $(hostname) task $SLURM_ARRAY_TASK_ID iter $NI rows $(echo $ROWS) out $CAMANCH_OUTDIR start $(date)"
FAIL=0
for ROW in $ROWS; do
  Rscript 01l_run_camanch_regional.R "$ROW"; RC=$?; echo "row $ROW exit $RC $(date)"; (( RC != 0 )) && FAIL=1
done
echo "end $(date)"; exit $FAIL
