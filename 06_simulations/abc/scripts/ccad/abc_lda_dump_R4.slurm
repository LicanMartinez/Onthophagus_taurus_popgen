#!/bin/bash
# abc_lda_dump_R4.slurm  Text dumps for the R4w/R4e/R4c LDA adequacy plots.
# See admin_docs/notes_wp3_abc_lda_plot.md for what these feed, and
# admin_docs/notes_wp3_abc_state.md section 6.6.6 for R4's own numbers.
#
# PRIOR SIDE ONLY, AND WHY THAT IS THE RIGHT FIRST STEP. R1/R2/R3 each needed a
# posterior layer because their prior LDA put the observed point outside the
# winner's cloud -- a false negative that narrowing the IDENTIFIED parameters to
# their estimated intervals resolved. That narrowing needs a parameter-estimation
# run, and R4 has none yet: the three sub-rounds have only had model choice. So
# dump the prior side first. If the observed point already sits inside the
# winner's prior cloud, adequacy is confirmed with no estimation run needed at
# all (the prior cloud is the wider target -- landing inside it is the stronger
# result). Only if it lands outside does an estim job become necessary, and
# only then for the sub-rounds that actually failed.
#
# NO --winner FLAGS. Unlike R2/R3, none of R4w/R4e/R4c is conditioned on a
# previous round's winner (NEEDS_WINNER is empty for all three in
# abc_build.py), so their headers build from design.json alone.
#
# COST. 3 stages x 8 scenarios x 2000 records = 48,000 records. R4's measured
# rate on 16 Mulatona cores is ~326 rec/min (job 298042), so ~2.5 h of honest
# simulation; 6 h requested leaves room for the per-scenario header rebuild
# overhead and still slots into a backfill window easily.

#SBATCH --job-name=ot_abc_lda_R4
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=0-06:00:00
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
chmod +x ./bin/diyabc "$DUMP"

for s in R4w R4e R4c; do
    echo "=== $s prior (8 scenarios) ==="
    bash "$DUMP" --stage "$s" --nscen 8 \
         --src "out_ot_abc_R4/$s" --out "$s/lda_prior" \
         --nper 2000 --threads "$NT"
done

echo "done."
