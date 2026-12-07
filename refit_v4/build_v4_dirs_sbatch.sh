#!/usr/bin/env bash
#SBATCH --job-name=v4_dirs
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/share/rwkays/rwkays/refit_v4/logs/build_dirs_%j.log
# v4 pilot run dirs for the species in SPP (space-separated), versions VERSIONS (default "c camonly"), then one SMOKE
# chain per run (300 + 200 iterations) into refit_v4/smoke_v4/. Chain wrapper: refit_v3/run_v3_chain_sbatch.sh.
DST=/usr/local/usrapps/rwkays/conda_envs/nimble_env; export PATH="$DST/bin:$PATH"
R4=/share/rwkays/rwkays/refit_v4; export RUN_ROOT=${RUN_ROOT:-$R4/HPC_v4} SMOKE_ROOT=${SMOKE_ROOT:-$R4/smoke_v4} VERSIONS=${VERSIONS:-c camonly} BTAG=${BTAG:-v4} MASK=${MASK:-v4u}
cd $R4; "$DST/bin/Rscript" build_v4_pilot_dirs.R $SPP || { echo "FAIL build"; exit 1; }
for sp in $SPP; do for v in $VERSIONS; do
  sbatch --job-name=${BTAG}smoke_${sp}_$v --mem=32G --time=04:00:00 --output=$R4/logs/smoke_%x_%j.log \
    --export=ALL,SPECIES=${sp}_${BTAG}_v3_win5_$v,CHAIN_ID=1,SMOKE=1,RUN_ROOT=$RUN_ROOT,SMOKE_ROOT=$SMOKE_ROOT /home/rwkays/isdm/refit_v3/run_v3_chain_sbatch.sh
done; done
