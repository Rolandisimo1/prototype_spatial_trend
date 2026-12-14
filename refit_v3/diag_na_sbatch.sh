#!/usr/bin/env bash
#SBATCH --job-name=v3_diagNA
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/home/rwkays/isdm/refit_v3/logs/diagNA_%j.log
DST=/usr/local/usrapps/rwkays/conda_envs/nimble_env; export PATH="$DST/bin:$PATH"
"$DST/bin/Rscript" /home/rwkays/isdm/refit_v3/diag_na_logprob.R $TOK
