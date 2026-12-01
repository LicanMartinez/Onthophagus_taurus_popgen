#!/bin/bash
# abc_ccad_R3.slurm  CCAD/Mulatona batch job for round R3 alone.
# Revision item G2.3. See admin_docs/notes_wp3_abc_state.md section 6.6.
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_R3.slurm
#
# WHY MULATONA, EVEN THOUGH R3 IS THE EXPENSIVE ROUND. Serafin is ~1.9x faster
# per wall-clock hour here (measured, not assumed: R2 ran 100k records in 2h27
# on Serafin's 64 cores and 150k in 6h58 on Mulatona's 32, i.e. 680 against 359
# records/min). It is also unreachable: with 80 jobs pending and every rome node
# allocated, `sbatch --test-only` puts the start at 2026-09-04, and the estimate
# does not move at ANY requested wall clock -- 4 h and 2 days give the same
# answer -- so this is queue position, not something a shorter job can backfill
# past. Mulatona has idle nodes and no queue of ours.
#
# The arithmetic that makes it fit. Corrida 2 measured R3 at 100k records in
# 12h23 on Serafin: North America carries 103 individuals and the stage has 9735
# loci, and per-record cost scales with both, which is why R3 costs 5x R2. Scaled
# by the 1.9x machine ratio, 160k records is ~38 h -- inside the 2-day ceiling of
# `mono`, with margin, and starting NOW instead of in four days.
#
# WHY 20000 PER SCENARIO AND NOT 25000. Eight scenarios at 25k is 200k records,
# ~47 h, which does not fit. 20k keeps all eight scenarios, including the
# three-source mixture, and lands at ~38 h. The scenario count is the part of
# the design worth protecting; the depth per scenario degrades gracefully.
#
# If it does hit the wall clock, nothing is lost: DIYABC tops up an existing
# reftable.bin and the driver resumes the stage, so a resubmission with RESUME=1
# continues rather than restarting. Mulatona's empty queue means that second
# submission starts immediately.

#SBATCH --job-name=ot_abc_R3
# `mono` is mononode, not monocore (MaxNodes=1, MaxCPUsPerNode=UNLIMITED);
# `batch` on Mulatona is AllowAccounts=iate and rejects this account.
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
# Just under the 2-day partition ceiling, against a ~38 h estimate.
#SBATCH --time=1-23:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

# -- what runs, and on what it is conditioned ---------------------------------
export STAGES="R3"
export WIN_R1=4   # native: France = rs*Italy + (1-rs)*Spain
export WIN_R2=1    # Australia founded from Italy ALONE (job 297681, p=0.876)
# RESUME=0 for the first submission: R3's design is new (eight sources, a
# transient pool, and R2's posterior imposed on the native arm) and stage-level
# resume reuses on-disk votes without checking which header produced them.
# SET IT TO 1 when resubmitting after a wall-clock kill, which is the whole
# point of keeping the table.
export RESUME="${RESUME:-0}"

# -- sizes --------------------------------------------------------------------
export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"                # per-stage floor
export NREF_PER_SC="${NREF_PER_SC:-20000}"   # 8 x 20k = 160k
export NTREE="${NTREE:-1000}"

# -- simulator batch and watchdog ---------------------------------------------
# BATCH is DIYABC's -g, the PARALLEL BATCH SIZE, not a flush interval: below the
# thread count it leaves cores idle.
export BATCH="${BATCH:-128}"
# A STALL budget, never a cap on how long a stage may take. R3 is precisely the
# stage a wall-clock timeout would have murdered: 12h23 of honest simulation.
export WATCHDOG="${WATCHDOG:-900}"
export WATCHDOG_MAX="${WATCHDOG_MAX:-7200}"
export MAXTRY="${MAXTRY:-200}"
export POLL="${POLL:-15}"

# Mulatona's compute nodes carry /usr/bin/python3; there is no miniforge in
# this home, unlike Serafin's.
# DO NOT hardcode /usr/bin/python3 here. It exists on Mulatona's compute nodes
# and on every login node, but NOT on Serafin's compute nodes -- where
# /usr/bin/python* does not exist at all, so the override turns into an
# instant exit 127 ("no usable python3"). That is exactly how job 430044 died
# in 2 seconds on rome60, 2026-10-01. abc_diyabc.sh already resolves this
# correctly on both clusters (command -v python3, else ~/miniforge3/bin/python3,
# verified as Python 3.13.13 on a rome compute node), so let it decide.
export PYTHON="${PYTHON:-$(command -v python3 || echo "$HOME/miniforge3/bin/python3")}"

export OUT="$SLURM_SUBMIT_DIR/out_${SLURM_JOB_NAME}"

echo "host=$(hostname) cpus=$NT stages=$STAGES win_R1=$WIN_R1 win_R2=$WIN_R2 resume=$RESUME"
echo "nref=$NREF per-scenario=$NREF_PER_SC ntree=$NTREE"
echo "batch=$BATCH watchdog=${WATCHDOG}s (stall) max=${WATCHDOG_MAX}s poll=${POLL}s"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

RESULTS_DIR=$HOME/ccad_results/ot_abc_R3_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
# reftable.bin STAYS in $OUT: step 2 of the pipeline (parameter estimation) runs
# over that same table, and at ~38 h of simulation it is the last thing to throw
# away. It is excluded from the copy only because it is large and regenerable.
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
echo "Reference table kept for parameter estimation in: $OUT/R3/reftable.bin"
