#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=01:30:00
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/cov_%x_%A_%a.log
# Stage 2 recovery: camera + iNat, species $SP, 5 scenarios x 100 reps; task t -> scenario (t-1)%/%20, reps 5 per task
set -euo pipefail; source $HOME/isdm/stream_sims/hpc/env_tmb.sh
SC=(m3 m3p5 zero p3 random); i=$((SLURM_ARRAY_TASK_ID - 1))
export SCENS=${SC[$((i / 20))]} REP_FROM=$(( (i % 20) * 5 + 1 )) NREP=5 OUT=/share/rwkays/rwkays/stream_sims/out/cov_${SP} SEED0=20261128
echo "task $SLURM_ARRAY_TASK_ID $SP $SCENS reps $REP_FROM..$((REP_FROM+4)) $(hostname) $(date)"
/usr/bin/time -v Rscript $SS_DIR/tests/t02_coverage.R 2>&1 | grep -E "done|Maximum resident|Elapsed|Error|error"
