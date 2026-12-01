#!/bin/bash
# fsc2_demes_mulatona.slurm  fsc2 free estimation per Australian deme (PLAN D19), one Mulatona node per deme.
#
# Inputs from fsc2_demes_build.py: inputs/<deme>/. fsc2 -M is one thread per run, so the node runs
# NRUN independent ECM runs side by side (same settings as fsc2_profile.slurm: -n 1e5, 40 cycles, -C 10).
# Remote dir ~/ccad_jobs/ot_fsc2_demes/ with bin/fsc28 (copied from Serafin fsc2_A1/bin).
#   sbatch --export=ALL,DEME=Australia_East fsc2_demes_mulatona.slurm
#   sbatch --export=ALL,DEME=Australia_WestCanberra fsc2_demes_mulatona.slurm
# Output: runs/<deme>/run<NN>/OT/OT.bestlhoods (+ .brent_lhoods)

#SBATCH --job-name=ot_fsc2_deme
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=0-07:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

NSIM=${NSIM:-100000}; NCYC=${NCYC:-40}; NRUN=${NRUN:-32}
DEME=${DEME:?set DEME}
NT=$SLURM_CPUS_PER_TASK
FSC=$PWD/bin/fsc28
date
for i in $(seq -w 1 "$NRUN"); do
    d=runs/$DEME/run$i
    rm -rf "$d"; mkdir -p "$d"; cp inputs/$DEME/* "$d/"
    ( cd "$d" && "$FSC" -t OT.tpl -e OT.est -m -M -n "$NSIM" -L "$NCYC" -C 10 \
          -q -c1 -B1 --seed $((RANDOM * 32768 + RANDOM)) > fsc.log 2>&1 \
      || echo "run failed" >> fsc.log ) &
    while [ "$(jobs -rp | wc -l)" -ge "$NT" ]; do wait -n; done
done
wait
date
