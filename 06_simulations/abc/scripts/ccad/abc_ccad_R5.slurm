#!/bin/bash
# abc_ccad_R5.slurm  CCAD/Serafin batch job for R5.
# Revision item G2.3. See admin_docs/notes_wp3_abc_state.md section 6.6.9.
#
# THE QUESTION. Given R3's answer that North America descends from Australia,
# what happened INSIDE North America: one introduction or two, and if one, at
# which end did it land. Three scenarios (build_R5 in abc_build.py):
#   S1  two arrivals (Florida + midWest), east formed by admixture where the
#       two fronts met
#   S2  one arrival at Florida, then Florida -> east -> midWest
#   S3  one arrival at midWest, then midWest -> east -> Florida
# S2 and S3 are exact mirrors -- same parameters, same prior volume -- so a
# vote between them is data, not design asymmetry.
#
# WHY SERAFIN AND NOT MULATONA (2026-09-30). All three clusters are showing
# `draining@`, but that is a rolling `pmix` reboot issued 2026-09-29, not an
# outage: a node returns as soon as the job on it finishes. What differs is
# what is left running underneath.
#   Mulatona: ONE usable node (bdw01). bdw07 sits under a year-long RAM-fault
#     maintenance reservation through 2026-10-13, bdw06 is drained, and the
#     jobs holding the rest have 4-6 DAYS left. That is precisely the capacity
#     crunch that cost R4 four separate scheduling interruptions.
#   Mendieta: the GPU cluster, 20-core Ivy Bridge. DIYABC is pure CPU/OpenMP,
#     so this would burn GPU nodes other people need on the slowest core
#     available.
#   Serafin: 26 live 64-core Rome nodes (one idle at submission time) and the
#     longest-running job has ~7 h left -- fast turnover, fastest cores, and
#     the partition where R1/R2/R3 were actually measured.
#
# SIZING. R5.snp is 4 populations / 141 individuals / 6610 loci. Bracketed by
# two measured rates on 16 cores: R4w (5 pops, 78 ind, 8396 loci) ran at 326
# records/min and R3 (5 pops, 192 ind, 9735 loci) at 71. That puts R5 around
# 130-180 rec/min on 16 cores, so roughly 4x that on 64 -- about 2-3 h for the
# 100,000-record floor. --time=12:00:00 is deliberate margin that still
# backfills easily; a near-ceiling request is what stalled R4 in the queue.
#
# RECORD COUNT: NOTHING TO SET. The driver takes
# nref = max(NREF_PER_SC * n_scenarios, NREF), so the NREF=100000 floor gives
# 3 scenarios about 33,000 draws each -- above the 20-25k per scenario that
# R1-R4 used. Leave both alone.
#
# RESUME=1 is safe here for the reason abc_ccad_R4.slurm spells out at length:
# the header is rebuilt deterministically from the same design.json on every
# restart, and both reference-table-wiping bugs (2026-09-09 and 2026-09-13)
# are fixed, so a preemption costs nothing. Set RESUME=0 if the design changes
# before this job finishes.
#
# Submit from ~/ccad_jobs/ot_abc on Serafin:
#   sbatch abc_ccad_R5.slurm

#SBATCH --job-name=ot_abc_R5
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export STAGES="R5"
# No WIN_* pins: R5 takes no --winner. Its source arm is hardcoded as Australia
# aggregated -- R3's own answer -- rather than parameterised by a winner, so
# NEEDS_WINNER is empty. See build_R5's docstring.
export RESUME="${RESUME:-1}"

export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-100000}"                # per-stage floor; see above
export NREF_PER_SC="${NREF_PER_SC:-20000}"   # 3 x 20k < floor, so floor wins
export NTREE="${NTREE:-1000}"

# -g is the parallel BATCH size, not a flush interval: with -g below -t most
# cores idle. Keep it a multiple of NT.
export BATCH="${BATCH:-128}"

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
echo "nref=$NREF per-scenario=$NREF_PER_SC ntree=$NTREE batch=$BATCH"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

RESULTS_DIR=$HOME/ccad_results/ot_abc_R5_$SLURM_JOB_ID
mkdir -p "$RESULTS_DIR"
rsync -a --exclude='*.bin' --exclude='*.snp' --exclude='*.snpbin.txt' \
      "$OUT"/ "$RESULTS_DIR/"
cp -f *.out *.err "$RESULTS_DIR/" 2>/dev/null || true
echo "Job complete. Results in: $RESULTS_DIR"
echo "Reference table kept for parameter estimation in: $OUT/R5/reftable.bin"
