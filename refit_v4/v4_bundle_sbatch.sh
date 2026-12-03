#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/share/rwkays/rwkays/refit_v4/logs/bundle_%x_%j.log
# v4 bundle for one species (Roland 2026-12-03, item 4): the v3 win5 build (run_fleet_prep_v3.R, COVSET=v3, 2021-2025)
# on the SAME union iNat grid and union pins as v3, with the camera side rebuilt from the v4 record:
#   1. prep_camera_sites(union_cell) on umflist_v4_2008_2025.RDS (build_umflist_v4.R) -> refit_v4/forSPO_v4/
#   2. run_fleet_prep_v3.R with CAMERA_CACHE_DIR=forSPO_v4 -> refit_v4/bundles/<sp>_v4_v3_win5/ (shared-scale assert inside)
#   3. step4_collinearity.R on the bundle -> refit_v4/diagnostics/
# Writes ONLY new paths (refused if they exist). Usage: sbatch --job-name=v4b_<sp> --export=ALL,SP=<sp> v4_bundle_sbatch.sh
set -uo pipefail
: "${SP:?set SP}"
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
PE="$PROJ/HPC/conda_envs/plotting_env"
export PATH="$PE/bin:$PATH" PROJ_DATA="$PE/share/proj" PROJ_LIB="$PE/share/proj"
W=/home/rwkays/isdm/fleet_v2u; export NAME_CROSSWALK=$W/species_name_crosswalk.csv
R4=/share/rwkays/rwkays/refit_v4; export UMFLIST=$R4/umflist_v4_2008_2025.RDS
UG=$PROJ/output/inat_grids_union_fleet34; CAM=$R4/forSPO_v4
OUT=$R4/bundles/${SP}_v4_v3_win5; CM=$R4/cellmaps/${SP}_v4_v3_win5
[ -e "$OUT" ] && { echo "FAIL: $OUT exists"; exit 1; }; [ -e "$CM" ] && { echo "FAIL: $CM exists"; exit 1; }
[ -e "$CAM/${SP}_4SPO.RDS" ] && { echo "FAIL: $CAM/${SP}_4SPO.RDS exists"; exit 1; }
mkdir -p $CM $R4/diagnostics $R4/bundles
echo "host $(hostname) start $(date) species $SP umflist $UMFLIST"
cd "$PROJ" || exit 2
"$PE/bin/Rscript" -e "source('$W/prep_camera_sites.R'); d <- prep_camera_sites('$SP', 'union_cell', union_grid = '$UG/${SP}_inat_grid_union.csv', out_dir = '$CAM'); cat('V4 CAMERA', '$SP', 'nsite', nrow(d\$y), 'detecting', sum(rowSums(d\$y, na.rm = TRUE) > 0), '\n')" \
  || { echo "FAIL 1 camera prep"; exit 3; }
SPECIES=$SP MASK_TAG=v4u INAT_GRID="$UG/{species}_inat_grid_union.csv" \
CAMERA_CACHE_DIR=$CAM PINS_CSV=$W/union_pins.csv PIN_KIND=union \
OUT_DIR=$OUT CELLMAP_DIR=$CM YEAR_START=2021 YEAR_END=2025 WINDOW_TAG=win5 COVSET=v3 \
  "$PE/bin/Rscript" /home/rwkays/isdm/v2_prep/run_fleet_prep_v3.R || { echo "FAIL 2 bundle prep"; exit 4; }
"$PE/bin/Rscript" /home/rwkays/isdm/refit_v3/step4_collinearity.R $OUT/input_data_${SP}_v4u.RDS $SP $R4/diagnostics
RC=$?; echo "step4 exit $RC  end $(date)"; exit $RC
