#!/usr/bin/env bash
# REFIT v3 Step 7: 12 chains x 4 versions x 4 species = 192 chains (150000 samples + 10000 burn-in) from HPC_r2.
# Walltime = smoke-measured s/iter x 160000 x 1.4 + build; mem from smoke peak + ~7 GB for the stored samples.
set -u
cd /home/rwkays/isdm/refit_v3
REC=/share/rwkays/rwkays/refit_v3/pilot_submitted.txt; [ -e $REC ] && { echo "exists: $REC"; exit 1; }
res() { case "$1_$2" in
  white-tailed_deer_camonly|coyote_camonly|moose_camonly|eastern_chipmunk_camonly) echo "16G 1-00:00:00";;
  white-tailed_deer_*) echo "32G 5-12:00:00";;  coyote_*) echo "32G 6-00:00:00";;
  eastern_chipmunk_*) echo "24G 2-12:00:00";;    moose_*) echo "24G 1-06:00:00";; esac; }
for sp in white-tailed_deer coyote moose eastern_chipmunk; do for v in a b c camonly; do
  tok=${sp}_v2u_v3_win5_$v; read MEM TIME <<< "$(res $sp $v)"
  [ -d /share/rwkays/rwkays/refit_v3/HPC_r2/$tok ] || { echo "missing $tok"; exit 1; }
  for c in $(seq 1 12); do
    j=$(sbatch --parsable --job-name=v3p_${sp}_${v}_c$c --mem=$MEM --time=$TIME \
        --output=/share/rwkays/rwkays/refit_v3/HPC_r2/$tok/chain_${c}_%j.log \
        --export=ALL,SPECIES=$tok,CHAIN_ID=$c,RUN_ROOT=/share/rwkays/rwkays/refit_v3/HPC_r2 run_v3_chain_sbatch.sh)
    echo "$tok c$c job $j mem $MEM time $TIME" >> $REC
  done
done; done
wc -l < $REC
