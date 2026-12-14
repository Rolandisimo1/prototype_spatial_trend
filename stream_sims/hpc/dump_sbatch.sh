#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/dump_%A_%a.log
# stream_sims Stage 2: regenerate NIMBLE simulation rows (hpc/dump_rows.txt, one per array task) for the TMB checks.
# Same environment and inputs as the v3 simulation arrays (01k_tier1_v3_sbatch.sh / 01l_camanch_v3_sbatch.sh).
set -euo pipefail
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
export PATH="$PROJ/HPC/conda_envs/nimble_env/bin:$PATH"
cd "$PROJ/prototype_spatial_trend"
read -r DRV ROW BLK < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$HOME/isdm/stream_sims/hpc/dump_rows.txt")
export DRIVER=$DRV TIER1_BLOCK=${BLK/-/RW} SIM_INPUTS=prepped_sim_inputs_v3.RDS SIM_YEAR_SCALE=shared SIM_BASE=. N_REP=$([ "$DRV" = tier1 ] && echo 30 || echo 20)
export RANGE_CELLS=900 WINDOW_YEARS=5
export DUMP_DIR=/share/rwkays/rwkays/stream_sims/dumps
echo "task $SLURM_ARRAY_TASK_ID: $DRV row $ROW block $BLK N_REP $N_REP on $(hostname) $(date)"
Rscript "$HOME/isdm/stream_sims/R/dump_nimble_sim.R" "$ROW"
echo "end $(date)"
