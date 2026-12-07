#!/usr/bin/env bash
# Hibernation-windowed pilot chains (Roland 2026-12-07): bundle tag v4h, root HPC_v4h, 12 chains x 150000 + 10000 burn-in,
# same settings as the unwindowed v4 pilot (submit_v4_pilot.sh). Camera-only first (chipmunk, CGS), then chipmunk version c
# (32G) held until both camera-only sets are submitted -- it is submitted here too, after them, as Roland ordered.
# Walltimes as the v4 pilot (fewer camera sites now, so these are generous): chipmunk camonly 0-18:00, CGS camonly
# 0-17:00, chipmunk c 2-18:00. Memory: camonly 16G (v4 chipmunk camonly peak << 16G), chipmunk c 32G.
# 2026-12-08 (Roland): woodchuck (groundhog) and rock squirrel added, camera-only, with AND without the window; all four
# camera-only pairs run before chipmunk c. Unwindowed groundhog / rock squirrel go in HPC_v4 (tag v4), record
# pilot_v4_extra_submitted.txt. Walltimes for these two from their smoke s/iter x 160000 x 1.4 (set below after smokes).
# Usage: bash submit_v4h_pilot.sh camonly | nowin | c
set -u
cd /home/rwkays/isdm/refit_v3
RR=/share/rwkays/rwkays/refit_v4/HPC_v4h; REC=/share/rwkays/rwkays/refit_v4/pilot_v4h_submitted.txt; TAG=v4h
GH_TIME=${GH_TIME:?set GH_TIME (groundhog camonly walltime)}; RS_TIME=${RS_TIME:?set RS_TIME (rock squirrel camonly walltime)}
sub() { local tok=$1 n=$2 MEM=$3 TIME=$4; [ -d $RR/$tok ] || { echo "missing $tok"; exit 1; }
  ls $RR/$tok/chain_*_single.RDS >/dev/null 2>&1 && { echo "chain files exist in $tok"; exit 1; }
  grep -q "^$tok " $REC 2>/dev/null && { echo "already submitted: $tok"; exit 1; }
  for c in $(seq 1 $n); do
    j=$(sbatch --parsable --job-name=${TAG}_${tok#*_${TAG}_v3_win5_}_${tok%%_${TAG}_v3*}_c$c --mem=$MEM --time=$TIME \
        --output=$RR/$tok/chain_${c}_%j.log --export=ALL,SPECIES=$tok,CHAIN_ID=$c,RUN_ROOT=$RR run_v3_chain_sbatch.sh)
    echo "$tok c$c job $j mem $MEM time $TIME $(date +%F)" >> $REC; done; }
case "${1:-}" in
  camonly) sub eastern_chipmunk_v4h_v3_win5_camonly 12 16G 0-18:00:00
           sub california_ground_squirrel_v4h_v3_win5_camonly 12 16G 0-17:00:00
           sub groundhog_v4h_v3_win5_camonly 12 16G $GH_TIME
           sub rock_squirrel_v4h_v3_win5_camonly 12 16G $RS_TIME ;;
  nowin)   RR=/share/rwkays/rwkays/refit_v4/HPC_v4; REC=/share/rwkays/rwkays/refit_v4/pilot_v4_extra_submitted.txt; TAG=v4
           sub groundhog_v4_v3_win5_camonly 12 16G $GH_TIME
           sub rock_squirrel_v4_v3_win5_camonly 12 16G $RS_TIME ;;
  c)       sub eastern_chipmunk_v4h_v3_win5_c 12 32G 2-18:00:00 ;;
  *) echo "usage: $0 camonly|c"; exit 1 ;;
esac
wc -l < $REC
