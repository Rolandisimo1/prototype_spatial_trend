#!/usr/bin/env bash
#SBATCH --job-name=v3_dirs
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/home/rwkays/isdm/refit_v3/logs/build_dirs_%j.log
# REFIT v3 Step 7: build pilot run dirs for the species given in SPP (space-separated), then one SMOKE chain per run.
DST=/usr/local/usrapps/rwkays/conda_envs/nimble_env; export PATH="$DST/bin:$PATH"
cd /home/rwkays/isdm/refit_v3; export RUN_ROOT=${RUN_ROOT:-/share/rwkays/rwkays/refit_v3/HPC_r2}
"$DST/bin/Rscript" build_v3_pilot_dirs.R $SPP || { echo "FAIL build"; exit 1; }
for sp in $SPP; do for v in ${VERSIONS:-a b c camonly}; do
  sbatch --job-name=v3smoke_${sp}_$v --mem=32G --time=04:00:00 --output=/home/rwkays/isdm/refit_v3/logs/smoke_%x_%j.log \
    --export=ALL,SPECIES=${sp}_v2u_v3_win5_$v,CHAIN_ID=1,SMOKE=1,RUN_ROOT=$RUN_ROOT run_v3_chain_sbatch.sh
done; done
