#!/bin/bash
# abc_ccad_groups_R4.slurm  The conditional sub-rounds of R4 as restricted
# forests over an EXISTING reference table. No simulation, so this is minutes,
# not hours.
#
# WHAT IT ANSWERS. With external sources out of R4's menu (R2 settled that:
# Italy alone, posterior 0.876), each per-deme sub-round is a subset of the 16
# joint topologies, not a new model set. Mapping verified against the generated
# header (parent of West/East/Canberra per scenario):
#
#   R4.2w   West     <- {Italy, East, Canberra}   =  S1,  S9,  S13
#   R4.2e   East     <- {Italy, West, Canberra}   =  S1,  S4,  S7
#   R4.2c   Canberra <- {Italy, West, East}       =  S1,  S2,  S3
#
# S1 is the star (all three straight from Italy) and is shared by all three, as
# it must be: it is each sub-round's "no translocation" null.
#
# THIS RUN IS AGAINST THE 4-POPULATION TABLE (job 298999, Italy + the three
# demes, 320036 records). That table's overall winner fails the adequacy gate at
# 29.7%, and the failures are Italy's own diversity (HWm_1, HWv_1) plus every
# statistic that touches it -- the reason R4.1 is being re-simulated with Spain
# back in the DATA as a nuisance leaf. So treat what comes out of here as
# provisional: it validates the mechanism and gives an early read, and the same
# command re-run against the new table is what gets cited.
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_groups_R4.slurm

#SBATCH --job-name=ot_abc_groupsR4
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --exclude=bdw06,bdw07
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export RUN="${RUN:-$SLURM_SUBMIT_DIR/out_ot_abc_R4j/R4j}"
export OUT="${OUT:-$RUN/groups}"
export NT="$SLURM_CPUS_PER_TASK"
export NTREE="${NTREE:-1000}"
# The .lda file is ~66 MB per run and only the adequacy plot reads it; these
# runs are for votes, OOB and the confusion matrix.
export NOLINEAR="${NOLINEAR:-1}"

echo "host=$(hostname) cpus=$NT run=$RUN"
chmod +x ./bin/abcranger ./abc_groups_R4.sh

# The smoke test comes FIRST and is the point of the early submission: confirm
# that --groups DROPS the scenarios it does not list instead of erroring or
# silently keeping all 16. If the 3-class prior error rate is not far below the
# 16-class 0.450, something is wrong and the rest of the plan does not hold.
# SPECS is overridable so the same job runs the per-deme sub-rounds, the coarse
# family questions, or R4.3's cycle-pruned menus. Derive them with
# abc_r4_groups.py rather than typing scenario numbers -- the numbering comes
# from an enumeration and a hand-kept list rots the first time it changes:
#   python3 abc_r4_groups.py --header <run>/headerRF.txt       # R4.2 sub-rounds
#   python3 abc_r4_groups.py --header ... --families           # coarse questions
#   python3 abc_r4_groups.py --header ... --fix West=East ...  # R4.3
SPECS="${SPECS:-R4.2w=1;9;13 R4.2e=1;4;7 R4.2c=1;2;3}"
echo "specs: $SPECS"
# shellcheck disable=SC2086  -- word splitting is the point: one arg per spec
./abc_groups_R4.sh $SPECS

RESULTS_DIR=$HOME/ccad_results/ot_abc_groupsR4_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
rsync -a --exclude='*.lda' "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
