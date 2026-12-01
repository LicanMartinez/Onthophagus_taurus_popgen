#!/bin/bash
# abc_ccad_R4.slurm  CCAD/Mulatona batch job for R4w + R4e + R4c, sequentially.
# Revision item G2.3. See admin_docs/notes_wp3_abc_state.md section 6.6.6.
#
# WHY ONE JOB, SEQUENTIAL, AND NOT THREE PARALLEL SUBMISSIONS. Mulatona has
# only 16 free cores right now (bdw05; bdw02/bdw03 fully allocated,
# bdw01/bdw04/bdw06/bdw07 all draining -- checked 2026-09-08). Three
# simultaneous 16-core jobs would just queue against each other for the same
# node. None of R4w/R4e/R4c is conditioned on another (NEEDS_WINNER is empty
# for all three), so running them back to back in one allocation is exactly
# as fast as three separate ones would be if they could all start at once,
# without needing three times the free capacity.
#
# THE ARITHMETIC. Size probe (job 298042, 2026-09-08): 6080-832=5248 records
# between elapsed 3m14s and 19m20s, i.e. 326 records/min steady-state on 16
# cores -- far cheaper than R3 (192 individuals, 9735 loci; ~71 rec/min on
# Mulatona) because R4w/e/c have fewer than half the individuals (78) and
# slightly fewer loci (8396). 160,000 records (8 scenarios x 20,000, R1/R2/R3's
# convention) is ~8.2h per sub-round on 16 cores, ~25h for all three -- well
# inside the 2-day `mono` ceiling even with a generous safety margin.
#
# PREEMPTION, AND WHY RESUME=1 HERE (2026-09-09). The first submission
# (job 298044, RESUME=0) got preempted twice inside 24h by another user's
# fairshare-favoured job array once we had burned enough CPU time to drop our
# own priority -- Mulatona has no dedicated allocation for this account, so
# this is a real, recurring risk, not a one-off. With RESUME=0, every restart
# re-executed this script from the top and abc_diyabc.sh unconditionally wiped
# reftable.bin before resimulating, discarding whatever the previous attempt
# had built (confirmed: a restart's record count matched a from-zero rate, not
# a top-up). Fixed 2026-09-09: abc_diyabc.sh now resumes an existing
# reftable.bin instead of deleting it, gated on RESUME=1 -- exactly the
# behaviour DIYABC itself already supports (a fresh invocation reads the file,
# reports rt.nrec=<n>, tops up to -r) and the driver was simply never using.
# Safe here because the header is rebuilt deterministically from the same
# design.json/abc_build.py on every restart; set RESUME=0 instead if the
# design changes before this job finishes.
#
# WHY --time=10:00:00 AND NOT THE FULL ~25h ESTIMATE (2026-09-09). Job 298137
# (same STAGES, --time=1-23:00:00) sat PENDING(Priority) for 4+ hours with its
# squeue --start estimate frozen at the same instant the whole time -- real
# queue-position stagnation, not backfill running slow. A near-max walltime
# request is exactly what makes a job hard to backfill: the scheduler needs a
# gap that long, free, on one node, and none opens. Now that RESUME=1 makes an
# interrupted run resumable for free, there is no reason to ask for more than
# one sub-round needs (~8.2h) plus margin -- a short request slots into far
# more backfill windows. If the job is killed by the time limit before all
# three stages finish, just resubmit unchanged: RESUME=1 picks up mid-table,
# and a stage whose modelchoice_out.predictions already exists is skipped
# outright (see the stage-level RESUME check in abc_diyabc.sh).
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_R4.slurm

#SBATCH --job-name=ot_abc_R4
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --exclude=bdw06,bdw07
#SBATCH --time=10:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export STAGES="R4w R4e R4c"
# 1, not 0: see the preemption note above. Only the FIRST submission of a
# fresh design should use RESUME=0 (R3's caution about stage-level reuse
# still applies to modelchoice_out.predictions -- see abc_ccad_R3.slurm --
# but that never gets far enough to exist here, since preemption keeps
# hitting mid-reftable).
export RESUME="${RESUME:-1}"

export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"
export NREF_PER_SC="${NREF_PER_SC:-20000}"   # 8 x 20k = 160k, matches R1/R2/R3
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

RESULTS_DIR=$HOME/ccad_results/ot_abc_R4_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
echo "Reference tables kept for parameter estimation in: $OUT/{R4w,R4e,R4c}/reftable.bin"
