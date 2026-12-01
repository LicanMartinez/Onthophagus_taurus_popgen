#!/bin/bash
# abc_ccad_R4j.slurm  CCAD/Mulatona batch job for R4j -- the JOINT model of the
# three Australian demes. Revision item G2.3.
# See admin_docs/notes_wp3_abc_state.md section 6.6.7 and build_R4j in
# abc_build.py for the design and why the times are named by edge.
#
# WHY THIS ROUND AT ALL, IN ONE PARAGRAPH. R4w/R4e/R4c each answered for one
# Australian deme while freezing the other two as "founded from Italy", an
# assumption the other sub-rounds falsify for West and Canberra -- so all three
# ran on a misspecified background. It shows in the adequacy gate: the only
# among-deme statistics R4w's winner fails are the pairs involving CANBERRA
# (FST2m/v_3.5, _4.5), whose history R4w had frozen wrong, while the West-East
# pair its own translocation connects (FST2m_3.4) passes. R4j puts the three
# demes in one model so the background is no longer asserted.
#
# THE EXTERNAL SOURCE IS NOT RE-ASKED HERE. R2 settled it with Australia
# aggregated (Italy alone / Spain alone / ghost alone / three mixtures ->
# ITALY ALONE, posterior 0.876), and R4 asked again per deme with the same six
# source options plus two translocations; Spain and the ghost lost in all three
# sub-rounds. So R4j roots in Italy and varies only the topology. Spain is also
# dropped from the subset: it enters as an n=10 leaf with no structure of its
# own and accounted for 8 of the 14 statistics R4w's winner failed.
#
# THE ARITHMETIC. 16 scenarios x 20,000 = 320,000 records, keeping the
# NREF_PER_SC convention of every round since R1. Measured rate for this stage
# is ~450 rec/min on 16 Mulatona cores (R4j v1, job 298975: 68 individuals,
# 7083 loci, 4 sampled populations -- faster than R4's 326 rec/min, which had
# more of each). So ~12 h.
#
# --time STAYS AT 12 h AND IS NOT RAISED TO COVER THE FULL ESTIMATE. A
# near-ceiling walltime request backfills badly: job 298137 sat PENDING for
# 4+ h asking for 1d23h while short jobs slotted past it. With RESUME=1 a
# timeout costs nothing -- resubmit unchanged and DIYABC tops the same
# reftable.bin up from where it stopped. Better to be resubmitted once than to
# wait half a day for a slot.
#
# WHY 16 SCENARIOS AND NOT A HAND-PICKED FEW. With pure merges and three demes
# ultimately from Italy, the possible histories are the trees on four labelled
# vertices rooted at Italy: exactly 16 by Cayley, enumerated in build_R4j.
# Emitting all of them means the menu is the complete space, so no reviewer can
# ask why a particular alternative was left out.
#
# WATCH THE OOB BEFORE THE WINNER. 16 topologies is a lot to separate and some
# differ by a single edge. If modelchoice_out.ooberror is poor, the winner
# means nothing regardless of its posterior -- that is exactly what retired
# R1b at OOB 0.49. Read the confusion matrix first.
#
# RESUME=1 IS SAFE AND IS THE DEFAULT. Both reference-table wipe-on-restart
# bugs are fixed in abc_diyabc.sh (2026-09-09 and 2026-09-13): the table is
# resumed rather than deleted, and the locus-count probe no longer destroys it
# before the resume check can see it. Set RESUME=0 only if build_R4j or the
# priors change before this job finishes -- the stage-level reuse check keys on
# modelchoice_out.predictions existing, and nothing verifies it came from the
# current header.
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_R4j.slurm

#SBATCH --job-name=ot_abc_R4j
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --exclude=bdw06,bdw07
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export STAGES="R4j"
export RESUME="${RESUME:-1}"

export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"
export NREF_PER_SC="${NREF_PER_SC:-20000}"   # 6 x 20k = 120k
export NTREE="${NTREE:-1000}"

export BATCH="${BATCH:-64}"
export WATCHDOG="${WATCHDOG:-900}"
export WATCHDOG_MAX="${WATCHDOG_MAX:-7200}"
export MAXTRY="${MAXTRY:-200}"
export POLL="${POLL:-15}"

export PYTHON="${PYTHON:-/usr/bin/python3}"
export OUT="$SLURM_SUBMIT_DIR/out_${SLURM_JOB_NAME}"

echo "host=$(hostname) cpus=$NT stages=$STAGES resume=$RESUME"
echo "nref_per_sc=$NREF_PER_SC ntree=$NTREE batch=$BATCH"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

RESULTS_DIR=$HOME/ccad_results/ot_abc_R4j_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
# Step 2 of the canonical pipeline (abc_estimparam.slurm) re-reads this table
# rather than simulating anything new, and R4j exists largely FOR that step --
# the dating of the entry times and the per-deme Ne changes. Do not delete it.
echo "Reference table kept for parameter estimation in: $OUT/R4j/reftable.bin"
