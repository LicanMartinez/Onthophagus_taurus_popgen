#!/bin/bash
# abc_ccad_R2.slurm  CCAD/Mulatona batch job for round R2 alone.
# Revision item G2.3. See admin_docs/notes_wp3_abc_state.md section 6.5.
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_R2.slurm
#
# WHY R2 ALONE, AND NOT THE CHAIN. R1 is finished and validated: scenario 4,
# posterior 0.633 (job 407707 on Serafin), and its adequacy check passes at
# 2.0% of summary statistics outside the 95% predictive interval once its own
# posterior is used as the prior (jobs 297675/297678 on Mulatona). Re-running
# it would cost hours to reproduce a number we already trust. R3 is NOT run
# here on purpose -- it is designed against R2's answer, which does not exist
# yet, and abc_build.py now refuses to build it rather than silently
# reusing the four-source scenario numbering that R2 no longer has.
#
# WHY MULATONA AND NOT SERAFIN. Serafin is the faster machine and the wrong
# one today: 32 pending BTM_map array elements with an estimated start of
# 2026-09-01T15:52, against MaxJobs=4 on the rome association, which is already
# full. This job would sit behind all of it. Mulatona has two idle nodes, no
# queue of ours, and a 2-day limit on `mono`. Half the cores of a slower
# generation costs roughly 2.5x in wall clock -- about 6 h against 2.5 h -- and
# still finishes a day before Serafin would start. The binaries in ./bin are
# the ones that already ran here for the parameter estimation, so the AVX2
# question is settled by evidence rather than by inspection.

#SBATCH --job-name=ot_abc_R2
# `mono` and not `batch`: Mulatona's batch partition is AllowAccounts=iate and
# this account is conicet, so sbatch rejects it outright with "Invalid account
# or account/partition combination". `mono` is mononode, NOT monocore --
# MaxNodes=1, MaxCPUsPerNode=UNLIMITED -- so a 32-thread job on one node is
# exactly what it is for. Its 2-day ceiling is the binding limit here, and the
# estimate is ~7 h.
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
# 20 h against an estimated ~6 h of simulation plus ~1 h of forest. The margin
# is cheap here -- nothing of ours is queued behind it -- and the alternative,
# a stage killed at the wall clock, costs a full resubmission.
#SBATCH --time=0-20:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

# -- what runs, and on what it is conditioned ---------------------------------
export STAGES="R2"
export WIN_R1=4          # native topology: France = rs*Italy + (1-rs)*Spain
# RESUME=0 IS NOT OPTIONAL. The stage-level resume reuses whatever votes it
# finds on disk without checking which header produced them, and R2's header
# changed completely on 2026-08-31 (four candidate sources became six, with a
# different numbering and a narrowed native backbone). Reusing would report the
# old design's winner as the new design's.
export RESUME=0

# -- sizes --------------------------------------------------------------------
export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"                # per-stage floor
export NREF_PER_SC="${NREF_PER_SC:-25000}"   # draws per SCENARIO -> 6 x 25k = 150k
export NTREE="${NTREE:-1000}"

# -- simulator batch and watchdog ---------------------------------------------
# BATCH is DIYABC's -g, the PARALLEL BATCH SIZE, not a flush interval: below the
# thread count it leaves cores idle. 64 is two batches per core-sweep on 32
# threads, so a killed batch costs ~64 records and no more.
export BATCH="${BATCH:-64}"
# WATCHDOG is a STALL budget -- seconds during which reftable.bin gains nothing
# -- never a cap on how long a stage may take. Wall-clock timeouts are what
# would have killed a healthy 7h37m R3 in job 406631.
export WATCHDOG="${WATCHDOG:-600}"
export WATCHDOG_MAX="${WATCHDOG_MAX:-7200}"
export MAXTRY="${MAXTRY:-200}"
export POLL="${POLL:-15}"

# Mulatona's compute nodes carry /usr/bin/python3 (3.9); there is no miniforge
# in this home, unlike Serafin's. The builder is stdlib-only on purpose.
# DO NOT hardcode /usr/bin/python3 here. It exists on Mulatona's compute nodes
# and on every login node, but NOT on Serafin's compute nodes -- where
# /usr/bin/python* does not exist at all, so the override turns into an
# instant exit 127 ("no usable python3"). That is exactly how job 430044 died
# in 2 seconds on rome60, 2026-10-01. abc_diyabc.sh already resolves this
# correctly on both clusters (command -v python3, else ~/miniforge3/bin/python3,
# verified as Python 3.13.13 on a rome compute node), so let it decide.
export PYTHON="${PYTHON:-$(command -v python3 || echo "$HOME/miniforge3/bin/python3")}"

export OUT="$SLURM_SUBMIT_DIR/out_${SLURM_JOB_NAME}"

echo "host=$(hostname) cpus=$NT stages=$STAGES win_R1=$WIN_R1 resume=$RESUME"
echo "nref=$NREF per-scenario=$NREF_PER_SC ntree=$NTREE"
echo "batch=$BATCH watchdog=${WATCHDOG}s (stall) max=${WATCHDOG_MAX}s poll=${POLL}s"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

RESULTS_DIR=$HOME/ccad_results/ot_abc_R2_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
# The reference table is large and regenerable; the votes, the prior check and
# the header that produced them are neither. reftable.bin STAYS in $OUT: the
# parameter-estimation step of the canonical pipeline runs abcranger over that
# same table, so deleting it would mean simulating 150k datasets twice.
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
echo "Reference table kept for parameter estimation in: $OUT/R2/reftable.bin"
