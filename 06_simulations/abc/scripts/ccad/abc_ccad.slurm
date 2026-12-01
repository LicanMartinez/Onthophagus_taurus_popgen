#!/bin/bash
# abc_ccad.slurm  CCAD/Serafin batch job for the DIYABC-RF nested rounds
# Revision item G2.3. See admin_docs/PLAN.md WP3 and scripts/abc_diyabc.sh.
#
# Submit from ~/ccad_jobs/ot_abc on Serafin:
#   sbatch abc_ccad.slurm
#
# Serafin: 64 cores and 257 GB per rome node; `multi` caps at 2 days, which is
# why the reference-table size is a parameter rather than "as many as possible".
#
# NOT run from scratch. The whole working set (SNP subsets + reference tables)
# is a few GB and the job is compute-bound, not I/O-bound -- unlike the GONE /
# Stairway Plot 2 jobs, which are the opposite and do need scratch. Keeping it
# in $HOME means a job that hits the wall clock still leaves every completed
# round on disk, and the chain can be resumed instead of restarted.

#SBATCH --job-name=ot_abc_diyabc
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
# 12 h, not the 2 days job 407707 asked for. R1/R2/R3 are being reused
# (their headers rebuild byte-identical under the fixed builder), so this
# job is R4a + R4b only: ~6.5 h at the rates job 407707 measured on 64
# cores. A tighter wall clock backfills far sooner on a partition that has
# been sitting at 62/64 nodes allocated, and stage-level resume bounds the
# downside -- if the clock runs out with R4a done, only R4b needs resending.
#SBATCH --time=0-12:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"     # params$abc_n_reftable (per-stage floor)
export NREF_PER_SC="${NREF_PER_SC:-25000}"   # draws per SCENARIO
export NTREE="${NTREE:-1000}"     # params$abc_n_trees

# Simulator batch and watchdog. Exported here rather than left to the driver's
# defaults so the production settings are visible in the job that uses them.
#
# BATCH is DIYABC's -g, the PARALLEL BATCH SIZE ("number of particles simulated
# in a single batch"), not just a flush interval. Below the thread count it
# leaves cores idle -- 25 would have used 25 of these 64. 128 is two batches
# per core-sweep, so a killed batch costs ~128 records and no more.
export BATCH="${BATCH:-128}"
# WATCHDOG is a STALL budget: seconds during which reftable.bin gains nothing.
# A healthy stage flushes a batch every few seconds here, so 600s without a
# single record is unambiguous. It is NOT a cap on how long a stage may take --
# that was the bug that would have killed R3 (7h37m of honest work in job
# 406631) after 40 kills. See abc_watchdog_test.sh.
export WATCHDOG="${WATCHDOG:-600}"
export WATCHDOG_MAX="${WATCHDOG_MAX:-7200}"  # budget ceiling: past it, stage is dead
export MAXTRY="${MAXTRY:-200}"    # backstop only; WATCHDOG_MAX is the real limit
export POLL="${POLL:-15}"         # seconds between progress polls
# Per-job-name output tree. The smoke test and the production run are the same
# script with different sizes, so without this they share out/ and a smoke test
# submitted while the real job is queued silently overwrites its results.
export OUT="$SLURM_SUBMIT_DIR/out_${SLURM_JOB_NAME}"

echo "host=$(hostname) cpus=$NT nref=$NREF/scenario=$NREF_PER_SC ntree=$NTREE"
echo "batch=$BATCH watchdog=${WATCHDOG}s (stall) max=${WATCHDOG_MAX}s poll=${POLL}s"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

RESULTS_DIR=$HOME/ccad_results/ot_abc_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
# The reference tables are large and regenerable; the votes, the model-check
# PCA and the headers that produced them are neither.
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
