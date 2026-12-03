#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
# REFIT v3 pilot chain wrapper: 150000 samples + 10000 burn-in (the current fleet settings, run_ctr_sbatch.sh).
# mem/time on the sbatch line. ENV: SPECIES (run dir token under refit_v3/HPC), CHAIN_ID. Writes only into its run dir.
set -uo pipefail
DST=/usr/local/usrapps/rwkays/conda_envs/nimble_env
export PATH="$DST/bin:$PATH"; export RUN_ROOT=${RUN_ROOT:-/share/rwkays/rwkays/refit_v3/HPC_r2}; export TMPDIR=/share/rwkays/rwkays/tmp
# SMOKE=1: short run (NITER 300, NBURNIN 200) written to refit_v3/smoke/<run>/ so it can never block a real chain file
if [ "${SMOKE:-0}" = 1 ]; then export NITER=300 NBURNIN=200 OUT_DIR=${SMOKE_ROOT:-/share/rwkays/rwkays/refit_v3/smoke_r2}/$SPECIES; mkdir -p $OUT_DIR
else export NITER=${CHAIN_NITER:-150000} NBURNIN=${CHAIN_NBURNIN:-10000} OUT_DIR=$RUN_ROOT/$SPECIES; fi
echo "node: $(hostname)  start: $(date)  OUT_DIR: $OUT_DIR"
"$DST/bin/Rscript" $RUN_ROOT/$SPECIES/HPC_run_model_single_v3.R
RC=$?; echo "exit: $RC  end: $(date)"; exit $RC
