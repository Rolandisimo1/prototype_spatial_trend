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
# 2026-12-07 env overrides (defaults = the original v4 build): UMF (umflist file), BTAG (bundle tag, v4), MASK (v4u),
#   CAMDIR (forSPO_v4), YS / YE / WTAG (2021 / 2025 / win5). Hibernation build: UMF=umflist_v4_hib_2008_2025.RDS
#   BTAG=v4h MASK=v4h CAMDIR=forSPO_v4h, plus HIB_REPORT=1 (needs the unwindowed cache forSPO_v4/<sp>_4SPO.RDS; built
#   first if absent) -> refit_v4/hib_report/<sp>_<WTAG>.csv.
set -uo pipefail
: "${SP:?set SP}"
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
PE="$PROJ/HPC/conda_envs/plotting_env"
export PATH="$PE/bin:$PATH" PROJ_DATA="$PE/share/proj" PROJ_LIB="$PE/share/proj"
W=/home/rwkays/isdm/fleet_v2u; export NAME_CROSSWALK=$W/species_name_crosswalk.csv
R4=/share/rwkays/rwkays/refit_v4; export UMFLIST=$R4/${UMF:-umflist_v4_2008_2025.RDS}
BTAG=${BTAG:-v4} MASK=${MASK:-v4u} YS=${YS:-2021} YE=${YE:-2025} WTAG=${WTAG:-win5}
UG=$PROJ/output/inat_grids_union_fleet34; CAM=$R4/${CAMDIR:-forSPO_v4}
OUT=$R4/bundles/${SP}_${BTAG}_v3_${WTAG}; CM=$R4/cellmaps/${SP}_${BTAG}_v3_${WTAG}
[ -e "$OUT" ] && { echo "FAIL: $OUT exists"; exit 1; }; [ -e "$CM" ] && { echo "FAIL: $CM exists"; exit 1; }
[ -e "$CAM/${SP}_4SPO.RDS" ] && { echo "FAIL: $CAM/${SP}_4SPO.RDS exists"; exit 1; }
DIAG=$R4/diagnostics; [ "$BTAG" != v4 ] && DIAG=$R4/diagnostics_${BTAG}_${WTAG}; [ -e $DIAG/collinearity_${SP}.csv ] && { echo "FAIL: $DIAG/collinearity_${SP}.csv exists"; exit 1; }
mkdir -p $CM $DIAG $R4/bundles
echo "host $(hostname) start $(date) species $SP umflist $UMFLIST"
cd "$PROJ" || exit 2
if [ "${HIB_REPORT:-0}" = 1 ] && [ ! -e $R4/forSPO_v4/${SP}_4SPO.RDS ]; then   # unwindowed range reference
  UMFLIST=$R4/umflist_v4_2008_2025.RDS "$PE/bin/Rscript" -e "source('$W/prep_camera_sites.R'); d <- prep_camera_sites('$SP', 'union_cell', union_grid = '$UG/${SP}_inat_grid_union.csv', out_dir = '$R4/forSPO_v4'); cat('V4 CAMERA (no window)', '$SP', 'nsite', nrow(d\$y), '\n')" || { echo "FAIL 0 unwindowed camera prep"; exit 3; }
fi
"$PE/bin/Rscript" -e "source('$W/prep_camera_sites.R'); d <- prep_camera_sites('$SP', 'union_cell', union_grid = '$UG/${SP}_inat_grid_union.csv', out_dir = '$CAM'); cat('V4 CAMERA', '$SP', 'nsite', nrow(d\$y), 'detecting', sum(rowSums(d\$y, na.rm = TRUE) > 0), '\n')" \
  || { echo "FAIL 1 camera prep"; exit 3; }
SPECIES=$SP MASK_TAG=$MASK INAT_GRID="$UG/{species}_inat_grid_union.csv" \
CAMERA_CACHE_DIR=$CAM PINS_CSV=$W/union_pins.csv PIN_KIND=union \
OUT_DIR=$OUT CELLMAP_DIR=$CM YEAR_START=$YS YEAR_END=$YE WINDOW_TAG=$WTAG COVSET=v3 \
  "$PE/bin/Rscript" /home/rwkays/isdm/v2_prep/run_fleet_prep_v3.R || { echo "FAIL 2 bundle prep"; exit 4; }
"$PE/bin/Rscript" /home/rwkays/isdm/refit_v3/step4_collinearity.R $OUT/input_data_${SP}_${MASK}.RDS $SP $DIAG
RC=$?; echo "step4 exit $RC  end $(date)"
if [ "${HIB_REPORT:-0}" = 1 ]; then "$PE/bin/Rscript" /home/rwkays/isdm/refit_v4/hib_report.R $SP $YS $YE $WTAG || echo "FAIL hib_report"; fi
exit $RC
