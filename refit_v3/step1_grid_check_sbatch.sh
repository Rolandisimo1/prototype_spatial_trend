#!/usr/bin/env bash
#SBATCH --job-name=v3_step1_grid
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/home/rwkays/isdm/refit_v3/logs/step1_grid_%j.log
PE=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/HPC/conda_envs/plotting_env
export PATH="$PE/bin:$PATH" PROJ_DATA="$PE/share/proj" PROJ_LIB="$PE/share/proj"
Rscript /home/rwkays/isdm/refit_v3/step1_grid_check.R
