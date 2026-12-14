#!/usr/bin/env bash
#SBATCH --job-name=simv3_inputs
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/home/rwkays/isdm/refit_v3/logs/simv3_inputs_%j.log
# REFIT v3 Part A: build prepped_sim_inputs_v3.RDS next to the old inputs (refuses to overwrite).
PROJ=/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final
PE="$PROJ/HPC/conda_envs/plotting_env"; export PATH="$PE/bin:$PATH" PROJ_DATA="$PE/share/proj" PROJ_LIB="$PE/share/proj"
cd $PROJ/prototype_spatial_trend || exit 2
SIM_BASE=. OUT=$PROJ/prototype_spatial_trend/prepped_sim_inputs_v3.RDS \
GLM_CSV=/home/rwkays/isdm/refit_v3/bobcat_v3_camera_glm_coefficients.csv \
  "$PE/bin/Rscript" /home/rwkays/isdm/refit_v3/00v3_prep_sim_inputs.R
