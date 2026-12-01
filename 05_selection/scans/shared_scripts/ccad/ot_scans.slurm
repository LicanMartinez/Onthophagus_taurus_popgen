#!/bin/bash
#SBATCH --job-name=ot_scans
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com
# ot_scans.slurm  Harmonized genomic scans (D8) for every sigma on one packed Serafín node.
# Remote dir ~/ccad_jobs/ot_scans/ mirrors the repo root (see ot_scans_upload.ps1).
#   stage 1 (concurrent): SweepFinder2 -lu, 180 single-threaded tasks on 56 slots;
#                         af_scan (4 sigmas, serial) and ld_scan (4 sigmas, parallel)
#   stage 2: clr_collect + dcms per sigma (4 in parallel)
# Idempotent: CLR tasks skip outputs that exist, so a timed-out run is resubmitted
# as-is (switch to --partition=multi with a longer --time if short is not enough).
. /etc/profile
set -uo pipefail
cd "$HOME/ccad_jobs/ot_scans"
RS=${RS:-$HOME/miniforge3/envs/haplo/bin/Rscript}            # R 4.3.3 with Matrix, dplyr, ggplot2
SF2=${SF2:-$HOME/bruderatus_hortorum/software/SweepFinder2-main/SweepFinder2}   # compiled for B. ruderatus
SIGMAS="10 25 50 100"
mkdir -p logs
t0=$SECONDS

( for s in $SIGMAS; do OT_SIGMA=$s $RS 05_selection/scans/shared_scripts/af_scan.R > logs/af_sigma$s.log 2>&1; done ) &
P_AF=$!
for s in $SIGMAS; do OT_SIGMA=$s $RS 05_selection/scans/other_metrics/ld/scripts/ld_scan.R > logs/ld_sigma$s.log 2>&1 & done
SIGMAS="$SIGMAS" NPROC=56 STAGE_IN="$PWD/stagein" WORK="$PWD/work" SF2="$SF2" \
  bash 05_selection/scans/other_metrics/clr/scripts/clr_scan.sh > logs/clr_scan.log 2>&1
echo "CLR done ($((SECONDS - t0)) s), exit $?"
wait
echo "stage 1 done ($((SECONDS - t0)) s)"

for s in $SIGMAS; do
  ( OT_SIGMA=$s $RS 05_selection/scans/other_metrics/clr/scripts/clr_collect.R &&
    OT_SIGMA=$s $RS 05_selection/scans/other_metrics/dcms/scripts/dcms.R ) > logs/dcms_sigma$s.log 2>&1 &
done
wait
echo "stage 2 done ($((SECONDS - t0)) s)"
grep -h -E "Done in|FDR <|Error|halted" logs/*.log
