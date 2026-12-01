#!/bin/bash
# gone_usa_subsample_mulatona.slurm  Sample-size check for the Australian GONE discordance (PLAN D19, 2026-10-28).
#
# USA noX_no5 (103 ind.) subsampled by gone_subsample_prep.py to n = 20 (an Australian deme) and n = 38
# (all of Australia, the likely canonical GONE grouping), 20 replicates each, then run_one() of
# gone_subpops_dense_mulatona.slurm (PHASE=2, hc=0.05, REPS=40) at 2.0 2.5 3.0 3.5 cM/Mb.
# If the NA bottleneck survives at n = 20 / 38, sample size does not explain why Australia shows none.
#   cd ~/ccad_jobs/ot_gone_subdense && sbatch gone_usa_subsample_mulatona.slurm
# Output: out_usasub/Output_Ne_USA_n<N>_r<RR>_cM<X>, verify.tsv
#SBATCH --job-name=ot_gone_usasub
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=0-04:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
ROOT=$HOME/ccad_jobs/ot_gone_subdense; cd "$ROOT"
SUB=$ROOT/prep_usasub
PY=$HOME/miniforge3/bin/python
$PY gone_subsample_prep.py prep/USA "$SUB" 20 20 20261028
$PY gone_subsample_prep.py prep/USA "$SUB" 38 20 20261029
DEMES=$(ls "$SUB"/*.ped | xargs -n1 basename | sed 's/\.ped$//' | tr '\n' ' ')
PREP=$SUB OUT=$ROOT/out_usasub CMMBS="2.0 2.5 3.0 3.5" DEMES="$DEMES" bash gone_subpops_dense_mulatona.slurm
