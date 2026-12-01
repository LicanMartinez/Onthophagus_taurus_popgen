#!/bin/bash
# abc_lda_dumps_R1R2.slurm  One-off: text dumps for the R1 and R2 LDA plots.
# See admin_docs/notes_wp3_abc_lda_plot.md for what these feed and why.
#
# Priors for each posterior layer are the SAME ones already used for that
# round's real posterior check, so the LDA posterior cloud is the same sample
# the marginal prior-check-as-posterior-check already read:
#   R1 scenario 4: rs/tm1/tm2 (job 297678, variant B, 2.0% out)
#   R2  scenario 1: N1/N2/N3/Nb/rs (job 297692, 16.1% out)
#
# --src only supplies the *.snp; the header is always rebuilt fresh by
# abc_build.py, so a plain directory holding the .snp files is enough.
#
# Runs on one Mulatona node; small (4 and 6 scenarios, few pops), minutes not hours.

#SBATCH --job-name=ot_abc_lda
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=0-02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

NT="$SLURM_CPUS_PER_TASK"
export PYTHON=/usr/bin/python3
DUMP=./abc_lda_dump.sh

echo "=== R1 prior (4 scenarios) ==="
bash "$DUMP" --stage R1 --nscen 4 \
     --src snp --out R1/lda_prior --nper 2000 --threads "$NT"

echo "=== R1 posterior (scenario 4 only, R1's own posterior CI) ==="
bash "$DUMP" --stage R1 --only 4 \
     --src snp --out R1/lda_post --nper 2000 --threads "$NT" \
     --prior "rs=0.265,0.971" --prior "tm1=517,2449" --prior "tm2=1252,29375"

echo "=== R2 prior (6 scenarios) ==="
bash "$DUMP" --stage R2 --winner R1=4 --nscen 6 \
     --src snp --out R2/lda_prior --nper 2000 --threads "$NT"

echo "=== R2 posterior (scenario 1 only, R2's own posterior CI) ==="
bash "$DUMP" --stage R2 --winner R1=4 --only 1 \
     --src snp --out R2/lda_post --nper 2000 --threads "$NT" \
     --prior "Nb=114,1731" --prior "N1=5128.8,61822.7" --prior "N2=4834,86497.7" \
     --prior "N3=23967.5,97630.8" --prior "rs=0.4939,0.9584"

echo "done."
