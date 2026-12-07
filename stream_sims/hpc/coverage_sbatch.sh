#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/cov_%x_%A_%a.log
# Stage 2 recovery: camera + iNat, species $SP, 5 scenarios x 100 reps, $NPER reps per task, HYPER=0|1
# task t (1-based) -> scenario (t-1) %/% (100/NPER), reps ((t-1) %% (100/NPER)) * NPER + 1 ...
set -euo pipefail; source $HOME/isdm/stream_sims/hpc/env_tmb.sh
SC=(m3 m3p5 zero p3 random); i=$((SLURM_ARRAY_TASK_ID - 1)); per=$((100 / NPER))
export SCENS=${SC[$((i / per))]} REP_FROM=$(( (i % per) * NPER + 1 )) OUT=/share/rwkays/rwkays/stream_sims/out/cov_${SP}_${VTAG:-h$HYPER} SEED0=20261128 NREP=$NPER HYPER SIGP=${SIGP:-0} REML=${REML:-0}
echo "task $SLURM_ARRAY_TASK_ID $SP hyper=$HYPER $SCENS reps $REP_FROM..$((REP_FROM+NPER-1)) $(hostname) $(date)"
/usr/bin/time -v Rscript $SS_DIR/tests/t02_coverage.R 2>&1 | grep -E "done|Maximum resident|Elapsed|Error|error|terminate|bad_alloc|Killed|abort|nmax"
