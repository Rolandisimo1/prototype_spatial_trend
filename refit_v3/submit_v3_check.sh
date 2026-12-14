#!/usr/bin/env bash
# REFIT v3 item 3 check run (coyote + deer, c + camonly, 4 chains) and CGS pilot (c + camonly, 12 chains), root HPC_r3,
# feature-type detection covariate. 150000 samples + 10000 burn-in. Walltime = smoke s/iter (2026-12-02 smoke_r3) x 160000
# x 1.4 + build; coyote c 2.13 s/it, deer c 1.92, camonly ~0.23, CGS c 0.20, CGS camonly 0.07.
set -u
cd /home/rwkays/isdm/refit_v3
RR=/share/rwkays/rwkays/refit_v3/HPC_r3; REC=/share/rwkays/rwkays/refit_v3/check_r3_submitted.txt; [ -e $REC ] && { echo "exists: $REC"; exit 1; }
sub() { local tok=$1 n=$2 MEM=$3 TIME=$4; [ -d $RR/$tok ] || { echo "missing $tok"; exit 1; }
  for c in $(seq 1 $n); do
    j=$(sbatch --parsable --job-name=v3r3_${tok#*_v2u_v3_win5_}_${tok%%_v2u*}_c$c --mem=$MEM --time=$TIME \
        --output=$RR/$tok/chain_${c}_%j.log --export=ALL,SPECIES=$tok,CHAIN_ID=$c,RUN_ROOT=$RR run_v3_chain_sbatch.sh)
    echo "$tok c$c job $j mem $MEM time $TIME" >> $REC; done; }
sub coyote_v2u_v3_win5_c 4 32G 6-12:00:00
sub coyote_v2u_v3_win5_camonly 4 16G 1-00:00:00
sub white-tailed_deer_v2u_v3_win5_c 4 32G 5-12:00:00
sub white-tailed_deer_v2u_v3_win5_camonly 4 16G 1-00:00:00
sub california_ground_squirrel_v2u_v3_win5_c 12 16G 0-20:00:00
sub california_ground_squirrel_v2u_v3_win5_camonly 12 16G 0-08:00:00
wc -l < $REC
