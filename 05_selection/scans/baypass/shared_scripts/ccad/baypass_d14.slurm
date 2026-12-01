#!/bin/bash
#SBATCH --job-name=ot_bp_d14
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=0-01:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com
# baypass_d14.slurm  BayPass for the D14 deme-set check (demes9b, demes7b, demes7u) on one packed Serafin node.
# Submit with --export=ALL,STEP=omega|full|pod[,SETS=demes10]. Each BayPass run uses 2 threads, 32 runs at a time.
# Remote layout: ~/ot_baypass/{baypass_run.sh,<set>/}. Outputs land in ~/ot_baypass/<set>/out/.
. /etc/profile
export LD_LIBRARY_PATH=$HOME/software/lib:${LD_LIBRARY_PATH:-}   # libgfortran etc.: absent on the compute nodes
cd ~/ot_baypass
STEP=${STEP:?} SETS="${SETS:-demes9b demes7b demes7u}" ROOT=$HOME/ot_baypass SUBDIR= JOBS=32 THREADS=2 \
  BAYPASS=$HOME/software/baypass_public/sources/g_baypass bash baypass_run.sh
