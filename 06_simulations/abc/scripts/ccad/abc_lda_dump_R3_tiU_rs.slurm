#!/bin/bash
# abc_lda_dump_R3_tiU_rs.slurm  Follow-up posterior dump for R3's LDA check.
#
# WHY. The full-9-parameter posterior narrowing (lda_post/refstats_S4.txt,
# jobs 297829+297860+297861) put the observed point at d2=9.72, only 0.6% of
# posterior draws farther -- WORSE than the wide prior's own d2=3.31/17.9%,
# and the opposite of R1/R2 (narrowing improved centering there). That is the
# same shape as R2's marginal-check story (16.1% narrowing 5 params vs 3.4%
# narrowing rs alone, section 6.5.3): narrowing several Ne's jointly without
# narrowing the times to match breaks the joint covariance the LDA also sees.
#
# This dump narrows ONLY the two parameters the estimation actually pins down
# hardest and that the biological claim rests on -- tiU (41%) and rs (46%) --
# leaving N1/N3/N4/NbA/NbU/tm1/tm2 at R3's own wide (already R2-informed)
# defaults. If the observed point re-centers, R3's 0.6% was the same jointly-
# narrowed-Ne artifact as R2's. If it does not, the discrepancy is not that.

#SBATCH --job-name=ot_abc_lda_R3c
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=0-02:00:00
#SBATCH --exclude=bdw06,bdw07   # bdw06 mata estos jobs a 1:42 con exit 0:53 y cero output (5 veces, 2026-09-03); bdw07 drain$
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

echo "=== R3 posterior (scenario 4 only, tiU+rs narrowed only) ==="
bash "$DUMP" --stage R3 --winner R1=4 --winner R2=1 --only 4 \
     --src snp --out lda/R3_post_tiU_rs --nper 2000 --threads "$NT" \
     --prior "tiU=41,84" --prior "rs=0.71955,0.93459"

echo "done."
