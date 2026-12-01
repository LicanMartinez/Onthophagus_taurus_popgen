#!/bin/bash
# abc_s4_bigdump.slurm  Large text dump of ABC scenario 4 (R3 priors) for the consensus joint posterior (PLAN D19).
#
# The 2000-record lda_prior dump is too thin for rejection ABC. This re-runs
# abc_lda_dump.sh for scenario 4 alone under R3's PRIORS (no --prior overrides),
# NPER x NBATCH records, each batch its own first_records file. It never touches
# R3's canonical reftable.bin (fresh project dir, see abc_lda_dump.sh).
#
# Remote dir ~/ccad_jobs/ot_abc_s4big/ holds this script, abc_lda_dump.sh and
# abc_build.py (local copies) and symlinks to ../ot_abc/{bin,design.json,snp}.
#   NPER=2000 NBATCH=1 sbatch --partition=short --time=00:30:00 abc_s4_bigdump.slurm   # smoke / timing
#   NPER=5000 NBATCH=10 sbatch abc_s4_bigdump.slurm                                     # full
# Output: S4big/refstats_S4.txt  ->  local 04_demography/consensus/files/abc_s4big/

#SBATCH --job-name=ot_abc_s4big
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=0-06:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export PYTHON=$HOME/miniforge3/bin/python3   # Serafin has no /usr/bin/python3
NPER=${NPER:-5000}; NBATCH=${NBATCH:-10}
OUT=${OUT:-S4big}
date
bash ./abc_lda_dump.sh --stage R3 --winner R1=4 --winner R2=1 --only 4 \
     --src snp --out "$OUT" --nper "$NPER" --nbatch "$NBATCH" --threads "$SLURM_CPUS_PER_TASK"
date
