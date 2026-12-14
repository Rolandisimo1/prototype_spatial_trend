#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/home/rwkays/isdm/refit_v3/logs/bundle_%x_%j.log
# REFIT v3 Steps 2-4 for one pilot species: v3 bundle (run_fleet_prep_v3.R, COVSET=v3) on the SAME union iNat grid,
# union camera cache and union pins as the fitted win5 bundle, most recent five-year window 2021-2025, then the
# Step 4 collinearity check. Writes ONLY to $OUT (refused if it exists). Usage:
#   sbatch --job-name=v3b_<sp> --export=ALL,SP=<sp> v3_bundle_sbatch.sh
set -uo pipefail
: "${SP:?set SP}"
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
PE="$PROJ/HPC/conda_envs/plotting_env"
export PATH="$PE/bin:$PATH" PROJ_DATA="$PE/share/proj" PROJ_LIB="$PE/share/proj"
W=/home/rwkays/isdm/fleet_v2u; export NAME_CROSSWALK=$W/species_name_crosswalk.csv
R3=/share/rwkays/rwkays/refit_v3; OUT=$R3/bundles/${SP}_v2u_v3_win5
if [ "${V3_DIAG_ONLY:-0}" = 1 ]; then OUT=$R3/diag_runs/${SP}_$SLURM_JOB_ID; fi   # diagnosis: throwaway dir, never a bundle dir
[ -e "$OUT" ] && { echo "FAIL: $OUT exists -- refusing to reuse an output directory"; exit 1; }
CM=$R3/cellmaps/${SP}_v2u_v3_win5; [ "${V3_DIAG_ONLY:-0}" = 1 ] && CM=$R3/diag_runs/cellmaps_${SP}_$SLURM_JOB_ID; [ -e "$CM" ] && { echo "FAIL: $CM exists"; exit 1; }
mkdir -p $CM $R3/diagnostics   # OUT itself is created by the prep (it refuses a non-empty OUT_DIR)
echo "host $(hostname) start $(date) species $SP out $OUT"
cd "$PROJ" || exit 2
SPECIES=$SP MASK_TAG=v2u INAT_GRID="$PROJ/output/inat_grids_union_fleet34/{species}_inat_grid_union.csv" \
CAMERA_CACHE_DIR=$PROJ/data/forSPO_v2u PINS_CSV=$W/union_pins.csv PIN_KIND=union \
OUT_DIR=$OUT CELLMAP_DIR=$CM YEAR_START=2021 YEAR_END=2025 WINDOW_TAG=win5 COVSET=v3 \
  "$PE/bin/Rscript" /home/rwkays/isdm/v2_prep/run_fleet_prep_v3.R || { echo "FAIL steps 2-3 (prep stopped)"; exit 3; }
"$PE/bin/Rscript" /home/rwkays/isdm/refit_v3/step4_collinearity.R $OUT/input_data_${SP}_v2u.RDS $SP $R3/diagnostics
RC=$?; echo "step4 exit $RC  end $(date)"; exit $RC
