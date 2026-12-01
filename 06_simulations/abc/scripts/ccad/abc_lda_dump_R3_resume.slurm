#!/bin/bash
# abc_lda_dump_R3_resume.slurm  Continuation of abc_lda_dump_R3.slurm (job
# 297829 hit its 3h TIMEOUT after a mid-run requeue/restart, with scenarios
# 1-5 of the R3 prior already written to lda/R3_prior/). Finishes scenarios
# 6-8 and the posterior only -- does not redo 1-5.

#SBATCH --job-name=ot_abc_lda_R3b
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=0-05:00:00
#SBATCH --exclude=bdw06,bdw07
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

NT="$SLURM_CPUS_PER_TASK"
export PYTHON=/usr/bin/python3
DUMP=./abc_lda_dump.sh

for k in 6 7 8; do
  echo "=== R3 prior scenario $k ==="
  bash "$DUMP" --stage R3 --winner R1=4 --winner R2=1 --only "$k" \
       --src snp --out lda/R3_prior --nper 2000 --threads "$NT"
done

echo "=== R3 posterior (scenario 4 only, identified params narrowed) ==="
bash "$DUMP" --stage R3 --winner R1=4 --winner R2=1 --only 4 \
     --src snp --out lda/R3_post --nper 2000 --threads "$NT" \
     --prior "N1=5224.59,14016.2" --prior "N3=36777,95472.3" \
     --prior "N4=2902,91210.6" --prior "NbA=311,1564" \
     --prior "NbU=68.4361,1700" --prior "tiU=41,84" \
     --prior "tm1=1158,2379" --prior "tm2=5535.83,16156.8" \
     --prior "rs=0.71955,0.93459"

echo "done."
