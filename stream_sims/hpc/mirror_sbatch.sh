#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/share/rwkays/rwkays/stream_sims/logs/mirror_%A_%a.log
# one mirror fit per array task; task i = line i of hpc/dump_rows.txt
set -euo pipefail; source $HOME/isdm/stream_sims/hpc/env_tmb.sh
read -r DRV ROW BLK < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $SS_DIR/hpc/dump_rows.txt)
D=/share/rwkays/rwkays/stream_sims/dumps; O=/share/rwkays/rwkays/stream_sims/out/mirror; mkdir -p $O
if [ "$DRV" = tier1 ]; then F=tier1_${BLK}_row_$(printf %05d $ROW).rds; else F=camanch_row_$(printf %05d $ROW).rds; fi
[ -f $O/$F ] && { echo "exists $O/$F"; exit 0; }
/usr/bin/time -v Rscript $SS_DIR/R/fit_mirror.R $D/$F $O/$F 2>&1 | grep -v "^\s*\(Page\|Swaps\|File\|Socket\|Signals\|Volun\|Invol\|Average\|Exit\|Minor\|Major\)"
