#!/usr/bin/env bash
#SBATCH --job-name=s2_collect_v4s
#SBATCH --partition=compute
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/collect_v4s_%j.log
# Stage 2 v4 (p1r1_v4s) coverage per species + calibration factors over the three species (2026-12-18).
set -uo pipefail
source $HOME/isdm/stream_sims/hpc/env_tmb.sh; cd $SS_DIR; O=/share/rwkays/rwkays/stream_sims/out; R=/share/rwkays/rwkays/stream_sims/results_v4s
mkdir $R || exit 1
for s in coyote white-tailed_deer bobcat; do Rscript R/s2_collect_coverage.R $O/cov_${s}_p1r1_v4s $R/s2_coverage_cov_${s}_p1r1_v4s.csv & done
Rscript R/s2_calibrate.R $R/s2_calibration_factors_v4s_20261218.csv $O/cov_coyote_p1r1_v4s $O/cov_white-tailed_deer_p1r1_v4s $O/cov_bobcat_p1r1_v4s & wait; ls -l $R
