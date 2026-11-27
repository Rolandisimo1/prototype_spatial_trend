#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --ntasks=1
#SBATCH --output=/home/rwkays/isdm/sim_tier1/logs/tier1v3_%x_%A_%a.log
# -----------------------------------------------------------------------------
# REFIT v3 Tier 1 full run (Roland approved 2026-11-26): v3 inputs (prepped_sim_inputs_v3.RDS, sub-cells in
# cell50 order), shared calendar-year scale, blocks RW / VOL / SMALL, 2,000 + 8,000 iterations, 30 reps.
# NEW output dirs tier1_out_v3_<BLOCK>; the pre-fix tier1_out_RW / tier1_out_VOL are left untouched.
#   sbatch --job-name=t1v3_RW --array=<tasks> --mem=<M> --time=<T> \
#     --export=ALL,TIER1_BLOCK=RW,ROWS_PER_TASK=<K>,ROW_MAX=2400 01k_tier1_v3_sbatch.sh
# Task t runs rows (t-1)*K+1 .. t*K (capped at ROW_MAX); the driver skips rows already written.
# -----------------------------------------------------------------------------
set -uo pipefail
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
DST="$PROJ/HPC/conda_envs/nimble_env"; export PATH="$DST/bin:$PATH"
cd "$PROJ/prototype_spatial_trend" || exit 2
export SIM_INPUTS=prepped_sim_inputs_v3.RDS SIM_YEAR_SCALE=shared SIM_BASE=. N_REP=30 N_BURNIN=2000 N_ITER=8000
export TIER1_OUTDIR="$PROJ/prototype_spatial_trend/tier1_out_v3_${TIER1_BLOCK}"
K=${ROWS_PER_TASK:-1}
FIRST=$(( (SLURM_ARRAY_TASK_ID - 1) * K + 1 )); LAST=$(( SLURM_ARRAY_TASK_ID * K ))
(( LAST > ROW_MAX )) && LAST=$ROW_MAX
echo "node $(hostname) block $TIER1_BLOCK task $SLURM_ARRAY_TASK_ID rows $FIRST-$LAST start $(date)"
FAIL=0
for ROW in $(seq "$FIRST" "$LAST"); do
  Rscript 01k_run_tier1_volume.R "$ROW"; RC=$?
  echo "row $ROW exit $RC $(date)"; (( RC != 0 )) && FAIL=1
done
echo "end $(date)"; exit $FAIL
