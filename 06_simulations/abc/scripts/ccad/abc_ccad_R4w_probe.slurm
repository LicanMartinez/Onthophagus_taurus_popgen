#!/bin/bash
# abc_ccad_R4w_probe.slurm  Size probe for the R4 per-deme rounds (R4w/R4e/R4c
# all share the same shape: 8 scenarios, 78 individuals, 8396 loci -- see
# abc_build.py$build_R4 and admin_docs/notes_wp3_abc_state.md section 6.6.6).
#
# WHY A PROBE FIRST. R3 (5 pops, 192 individuals, 9735 loci) cost 38h for 160k
# records on Mulatona. R4w has fewer than half the individuals (78) and
# slightly fewer loci (8396), so it should be cheaper, but "should be" is not
# a number to commit 3 sub-rounds' worth of cluster time to -- measure the
# real records/min from reftable.log on a small table, then decide the full
# NREF_PER_SC/wall-clock budget for R4w/R4e/R4c from that.
#
# Only 16 cores are free right now (bdw05; bdw02/bdw03 fully allocated,
# bdw01/bdw04/bdw06/bdw07 all draining -- see admin_docs/notes_wp3_abc_state.md
# section 6.7 on why bdw06 is excluded regardless of what sinfo claims).
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona:
#   sbatch abc_ccad_R4w_probe.slurm

#SBATCH --job-name=ot_abc_R4wProbe
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --exclude=bdw06,bdw07
#SBATCH --time=03:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

export STAGES="R4w"
export RESUME=0

export NT="$SLURM_CPUS_PER_TASK"
export NREF="${NREF:-1000}"
export NREF_PER_SC="${NREF_PER_SC:-3000}"   # 8 x 3000 = 24000, a measuring stick
export NTREE="${NTREE:-100}"                # model-choice forest is not the point here

export BATCH="${BATCH:-64}"
export WATCHDOG="${WATCHDOG:-600}"
export WATCHDOG_MAX="${WATCHDOG_MAX:-3600}"
export MAXTRY="${MAXTRY:-200}"
export POLL="${POLL:-15}"

export PYTHON="${PYTHON:-/usr/bin/python3}"
export OUT="$SLURM_SUBMIT_DIR/out_${SLURM_JOB_NAME}"

echo "host=$(hostname) cpus=$NT stages=$STAGES"
echo "nref_per_sc=$NREF_PER_SC ntree=$NTREE batch=$BATCH"
chmod +x ./bin/diyabc ./bin/abcranger ./abc_diyabc.sh

./abc_diyabc.sh

echo "--- reftable.log (rate signal) ---"
cat "$OUT/R4w/reftable.log" 2>/dev/null || echo "not found"
echo "Probe complete. Full output in: $OUT/R4w/"
