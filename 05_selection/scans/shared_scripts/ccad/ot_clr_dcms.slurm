#!/bin/bash
#SBATCH --job-name=ot_clr_dcms
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com
# ot_clr_dcms.slurm  CLR (SweepFinder2 -lu, 64-wide) + clr_collect + dcms per sigma.
# Second half of ot_scans.slurm, for when af/ld are done and only the CLR chain is
# missing. Idempotent: resubmit as-is after a timeout.
. /etc/profile
set -uo pipefail
cd "$HOME/ccad_jobs/ot_scans"
RS=${RS:-$HOME/miniforge3/envs/haplo/bin/Rscript}
SF2=${SF2:-$HOME/bruderatus_hortorum/software/SweepFinder2-main/SweepFinder2}
SIGMAS="10 25 50 100"
mkdir -p logs; t0=$SECONDS

SIGMAS="$SIGMAS" NPROC=64 STAGE_IN="$PWD/stagein" WORK="$PWD/work" SF2="$SF2" \
  bash 05_selection/scans/other_metrics/clr/scripts/clr_scan.sh > logs/clr_scan.log 2>&1
echo "CLR exit $? ($((SECONDS - t0)) s)"

for s in $SIGMAS; do
  ( OT_SIGMA=$s $RS 05_selection/scans/other_metrics/clr/scripts/clr_collect.R &&
    OT_SIGMA=$s $RS 05_selection/scans/other_metrics/dcms/scripts/dcms.R ) > logs/dcms_sigma$s.log 2>&1 &
done
wait
echo "done ($((SECONDS - t0)) s)"
grep -h -E "Done in|FDR <|Error|halted|CLR values" logs/dcms_sigma*.log
