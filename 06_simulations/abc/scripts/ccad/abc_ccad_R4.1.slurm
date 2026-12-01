#!/bin/bash
# abc_ccad_R4.1.slurm  CCAD/Mulatona batch job for R4.1 -- the canonical R4, and
# the ONLY R4 round that simulates anything.
#
# See admin_docs/notes_wp3_abc_state.md section 6.6.7 and build_R41 in
# abc_build.py for the design; this header records what a reader needs before
# resubmitting it.
#
# WHAT IT ASKS. Which of the 16 possible rooted topologies relates Italy and the
# three Australian demes -- the complete space by Cayley (6 chains, 3 hubs, 1
# star, 6 "two from Italy"), enumerated in code so the menu is provably not a
# hand-picked subset. Pure merges, no admixture. Times are named by EDGE, which
# is what lets "a parent must exist when its child buds off" be declared per
# chainable pair and evaluated only where both edges exist -- and what leaves
# the STAR, the no-translocation null, unconstrained.
#
# WHY SPAIN IS IN THE .snp BUT NOT IN THE MENU. The external source is settled:
# R2 answered Italy alone with posterior 0.876 and the ghost voted 0.000, and
# the per-deme R4 asked again with Spain, ghost and their mixtures and rejected
# them three times out of three. So R4.1 does not re-ask it. Spain is here only
# as a sampled population that merges into Italy at `tm`, identical in all 16
# scenarios. That is not cosmetic: its predecessor R4j dropped Spain and the
# adequacy gate went from 13.1% to 29.7%, with the failures landing on ITALY's
# own diversity (HWm_1, HWv_1) and everything touching it. An Ne prior cannot
# fix that -- reaching the observed HWm_1 needs N1 around 100-160, the floor of
# the prior, and HWv_1 is outside the simulated range for every draw and flat in
# N1. The five-population configuration is the one where Italy demonstrably
# fits (R4w: HWm_1 p=0.44, HWv_1 p=0.25).
#
# WHAT COMES AFTER, AND WHAT DOES NOT NEED A JOB. R4.2 and R4.3 -- the per-deme
# sub-rounds and their cycle-pruned second iteration -- are NOT separate rounds
# any more. Without external sources in the menu each is a subset of these same
# 16 topologies, so they are read off THIS reference table with
# abcranger --groups (abc_groups_R4.sh / abc_ccad_groups_R4.slurm), in minutes.
# Their posteriors are CONDITIONAL on the background each freezes; cite them so.
#
# COST. 16 x 20000 = 320000 records. R4j did 320036 in 11h58m on 16 cores with 4
# populations, 118 statistics and 7083 loci; this is 5 populations, 131
# statistics and 8396 loci, so expect ~18-19 h, i.e. TWO submissions. That is
# deliberate: --time stays at 12 h because a long request backfills badly (job
# 298137 sat 4 h+ PENDING asking for 1d23h) and RESUME=1 makes resubmitting free
# -- DIYABC re-reads reftable.bin, reports rt.nrec and tops up to -r.
#
# RESUME=1 is safe here only because the header is stable. Set RESUME=0 if
# build_R41, the priors or R4.1.snp change, or the run will top up a table drawn
# under a different model and silently mix the two.
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_R4.1.slurm

#SBATCH --job-name=ot_abc_R41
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

export STAGES="R4.1"
export RESUME="${RESUME:-1}"

export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"
export NREF_PER_SC="${NREF_PER_SC:-20000}"   # 16 x 20k = 320k
export NTREE="${NTREE:-1000}"

export BATCH="${BATCH:-64}"
export WATCHDOG="${WATCHDOG:-900}"
export WATCHDOG_MAX="${WATCHDOG_MAX:-7200}"
export MAXTRY="${MAXTRY:-200}"
export POLL="${POLL:-15}"

# DO NOT hardcode /usr/bin/python3 here. It exists on Mulatona's compute nodes
# and on every login node, but NOT on Serafin's compute nodes -- where
# /usr/bin/python* does not exist at all, so the override turns into an
# instant exit 127 ("no usable python3"). That is exactly how job 430044 died
# in 2 seconds on rome60, 2026-10-01. abc_diyabc.sh already resolves this
# correctly on both clusters (command -v python3, else ~/miniforge3/bin/python3,
# verified as Python 3.13.13 on a rome compute node), so let it decide.
export PYTHON="${PYTHON:-$(command -v python3 || echo "$HOME/miniforge3/bin/python3")}"
export OUT="$SLURM_SUBMIT_DIR/out_${SLURM_JOB_NAME}"

echo "host=$(hostname) cpus=$NT stages=$STAGES resume=$RESUME"
echo "nref_per_sc=$NREF_PER_SC ntree=$NTREE batch=$BATCH"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

RESULTS_DIR=$HOME/ccad_results/ot_abc_R41_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
# This table is what R4.2, R4.3 and the parameter estimation all read. It is the
# expensive artefact of the whole work package -- do not delete it, and do not
# let a restart clobber it (R4w's went from 160036 records to 22272 that way).
echo "Reference table kept in: $OUT/R4.1/reftable.bin"
