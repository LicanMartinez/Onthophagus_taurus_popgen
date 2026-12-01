#!/usr/bin/env bash
# gone_variants_upload.sh  Stage and submit the D6 GONE variants on Serafin (2026-10-13).
#   noX      chr8 (the X) excluded
#   noX_no5  chr8 and chr5 (polymorphic inversion) excluded
# Prep written locally (WSL) by:
#   GONE_SET=subpops GONE_PREP_ONLY=1 [GONE_NO5=1] bash 04_demography/gone/scripts/gone.sh
# Each variant gets its own ROOT; gone_subpops.slurm (11 demes x 3 cM/Mb) and
# gone_calib.slurm (Australia/USA x cM/Mb 1..6) run unchanged on it, both on
# Serafin `short` (the previous runs took minutes).
# Run from WSL:  bash 04_demography/gone/scripts/ccad/gone_variants_upload.sh
set -euo pipefail
HERE=/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus/04_demography/gone/scripts/ccad
rsync -az "$HERE/gone_subpops.slurm" "$HERE/gone_calib.slurm" serafin:ccad_jobs/
for v in noX noX_no5; do
  ssh serafin "mkdir -p ~/ccad_jobs/ot_gone_$v/prep"
  rsync -az /home/lican/ot_demog/gone_subpops_$v/prep/*.ped /home/lican/ot_demog/gone_subpops_$v/prep/*.map \
    serafin:ccad_jobs/ot_gone_$v/prep/
  ssh serafin "cd ~/ccad_jobs/ot_gone_$v && sed -i 's/\r$//' ../gone_subpops.slurm ../gone_calib.slurm && \
    sbatch --partition=short --time=0-00:55:00 --job-name=ot_gone_sub_$v --export=ALL,ROOT=\$HOME/ccad_jobs/ot_gone_$v ../gone_subpops.slurm && \
    sbatch --job-name=ot_gone_cal_$v --export=ALL,ROOT=\$HOME/ccad_jobs/ot_gone_$v ../gone_calib.slurm"
done
