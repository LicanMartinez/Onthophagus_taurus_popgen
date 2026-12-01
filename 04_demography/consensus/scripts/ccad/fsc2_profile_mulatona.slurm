#!/bin/bash
# fsc2_profile.slurm  fastsimcoal2 likelihood profile over founding time (PLAN D19, phase 2).
#
# Array task i packs PER_TASK profile points x NRUN independent ECM runs on one
# Serafin node (fsc2 -M is one thread per run, so parallelism is across runs).
# Inputs from fsc2_profile_build.py: inputs/<point>/ and inputs/points.txt.
# Remote dir ~/ccad_jobs/ot_fsc2_profile/ with bin -> ../fsc2_A1/bin (fsc28).
#   smoke: NRUN=1 NCYC=2 sbatch --partition=short --time=00:40:00 --array=0-7 fsc2_profile.slurm
#   full:  sbatch --array=0-7 fsc2_profile.slurm
# Timing (smoke 437099): ~3 min per ECM cycle at -n 100000, one thread -> 40 cycles ~2 h.
# Mulatona (2026-10-28): tasks 5-7 moved from Serafin (queue); mono, 32 CPUs -> 60 runs in two waves, ~5 h.
#   sbatch --array=5-7 fsc2_profile_mulatona.slurm
# Output: runs/<point>/run<NN>/OT/OT.bestlhoods (+ .brent_lhoods); collected by consensus_fsc2_profile.R

#SBATCH --job-name=ot_fsc2_prof
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=0-07:00:00
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

NSIM=${NSIM:-100000}; NCYC=${NCYC:-40}; NRUN=${NRUN:-20}; PER_TASK=${PER_TASK:-3}
NT=$SLURM_CPUS_PER_TASK
FSC=$PWD/bin/fsc28
mapfile -t PTS < "${POINTS:-inputs/points.txt}"   # POINTS=inputs/points_fine.txt for the NA refinement
first=$((SLURM_ARRAY_TASK_ID * PER_TASK))
date
for p in "${PTS[@]:$first:$PER_TASK}"; do
    for i in $(seq -w 1 "$NRUN"); do
        d=runs/$p/run$i
        rm -rf "$d"; mkdir -p "$d"; cp "${INPUTS:-inputs}"/$p/* "$d/"
        ( cd "$d" && "$FSC" -t OT.tpl -e OT.est -m -M -n "$NSIM" -L "$NCYC" -C 10 \
              -q -c1 -B1 --seed $((RANDOM * 32768 + RANDOM)) > fsc.log 2>&1 \
          || echo "run failed" >> fsc.log ) &
        while [ "$(jobs -rp | wc -l)" -ge "$NT" ]; do wait -n; done
    done
done
wait
date
