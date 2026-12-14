#!/usr/bin/env bash
# v4 pilot chains (2021-2025): coyote, deer, moose, chipmunk, CGS; versions c + camonly; 12 chains each, 150000 samples
# + 10000 burn-in (the fleet / prior pilot pattern). Root HPC_v4. Walltime = smoke_v4 s/iter (2026-12-03) x 160000 x 1.4
# + build: coyote c 2.36, deer c 1.79, chipmunk c 0.98, moose c 0.38, CGS c 0.30; camonly coyote 0.73, deer 0.39,
# chipmunk 0.23, CGS 0.22, moose 0.10. Memory: smoke peak at end coyote c 13.9 GB, deer c 10.5, others < 6.4.
set -u
cd /home/rwkays/isdm/refit_v3
RR=/share/rwkays/rwkays/refit_v4/HPC_v4; REC=/share/rwkays/rwkays/refit_v4/pilot_v4_submitted.txt; [ -e $REC ] && { echo "exists: $REC"; exit 1; }
sub() { local tok=$1 n=$2 MEM=$3 TIME=$4; [ -d $RR/$tok ] || { echo "missing $tok"; exit 1; }
  for c in $(seq 1 $n); do
    j=$(sbatch --parsable --job-name=v4p_${tok#*_v4_v3_win5_}_${tok%%_v4_v3*}_c$c --mem=$MEM --time=$TIME \
        --output=$RR/$tok/chain_${c}_%j.log --export=ALL,SPECIES=$tok,CHAIN_ID=$c,RUN_ROOT=$RR run_v3_chain_sbatch.sh)
    echo "$tok c$c job $j mem $MEM time $TIME" >> $REC; done; }
sub coyote_v4_v3_win5_c 12 32G 6-12:00:00
sub white-tailed_deer_v4_v3_win5_c 12 32G 5-06:00:00
sub eastern_chipmunk_v4_v3_win5_c 12 16G 2-18:00:00
sub moose_v4_v3_win5_c 12 16G 1-04:00:00
sub california_ground_squirrel_v4_v3_win5_c 12 16G 0-22:00:00
sub coyote_v4_v3_win5_camonly 12 16G 2-00:00:00
sub white-tailed_deer_v4_v3_win5_camonly 12 16G 1-04:00:00
sub eastern_chipmunk_v4_v3_win5_camonly 12 16G 0-18:00:00
sub california_ground_squirrel_v4_v3_win5_camonly 12 16G 0-17:00:00
sub moose_v4_v3_win5_camonly 12 16G 0-08:00:00
wc -l < $REC
