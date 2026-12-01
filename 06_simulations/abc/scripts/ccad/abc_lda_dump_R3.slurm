#!/bin/bash
# abc_lda_dump_R3.slurm  One-off: text dumps for the R3 LDA plot.
# See admin_docs/notes_wp3_abc_lda_plot.md for what these feed and why, and
# admin_docs/notes_wp3_abc_state.md section 6.6 for R3's own numbers.
#
# Posterior layer narrows only the parameters R3's estimation (job 297821)
# found IDENTIFIED by the CI-width/prior-width criterion (cutoff ~70%, on the
# prior's own scale -- log for LU, linear for UN):
#   N1 40%  N3 68%  N4 50%  NbA 59%  NbU 47%  tiU 41%  tm1 46%  tm2 34%  rs 46%
# N2 (89%), N5 (76%) and tiA (78%) stay at build_R3's own defaults -- exactly
# what the real model-choice reference table (job 297695) already used for
# them, so leaving them out of --prior here is correct, not an omission.

#SBATCH --job-name=ot_abc_lda_R3
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=0-03:00:00
#SBATCH --exclude=bdw06,bdw07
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

echo "=== R3 prior (8 scenarios) ==="
bash "$DUMP" --stage R3 --winner R1=4 --winner R2=1 --nscen 8 \
     --src snp --out R3/lda_prior --nper 2000 --threads "$NT"

echo "=== R3 posterior (scenario 4 only, identified params narrowed) ==="
bash "$DUMP" --stage R3 --winner R1=4 --winner R2=1 --only 4 \
     --src snp --out R3/lda_post --nper 2000 --threads "$NT" \
     --prior "N1=5224.59,14016.2" --prior "N3=36777,95472.3" \
     --prior "N4=2902,91210.6" --prior "NbA=311,1564" \
     --prior "NbU=68.4361,1700" --prior "tiU=41,84" \
     --prior "tm1=1158,2379" --prior "tm2=5535.83,16156.8" \
     --prior "rs=0.71955,0.93459"

echo "done."
