#!/bin/bash
# abc_estimparam_serafin_short.slurm  STEP 2 of the per-round ABC pipeline, on
# Serafin `short` instead of Mulatona `mono`.
#
# Same computation as abc_estimparam.slurm (abcranger, one forest per parameter,
# NO new simulation). Exists because on 2026-10-12 Mulatona `mono` had all five
# usable nodes allocated (start estimate 2026-10-16) while Serafin `short` started
# at once. `short` caps at 1 h and Serafin allocates the whole node (>=60 CPUs),
# so abcranger gets all 64 threads. One parameter of R3 (160k x 119) takes
# ~1-2 min with 32 threads on Mulatona, so a handful of parameters fits easily.
#
# The reference table must be staged next to this script first (it is not on
# Serafin): reftable.bin + headerRF.txt + statobs_fixed.txt in $DIR.
#
#   STAGE=R3 SCEN=4 PARAMS="tbU tbA" sbatch abc_estimparam_serafin_short.slurm

#SBATCH --job-name=ot_abc_estim_sh
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=0-00:45:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -u

ROOT=${ROOT:-$HOME/ccad_jobs/ot_abc}
STAGE=${STAGE:-R3}
DIR=${DIR:-$ROOT/estim_$STAGE}
BIN=${BIN:-$ROOT/bin/abcranger}
NT=${SLURM_CPUS_PER_TASK:-64}
SCEN=${SCEN:-4}
PARAMS=${PARAMS:-"tbU tbA"}
NOOB=${NOOB:-2000}
NTREE=${NTREE:-1000}

cd "$DIR" || { echo "no such dir: $DIR" >&2; exit 1; }
echo "host=$(hostname) threads=$NT stage=$STAGE scen=$SCEN noob=$NOOB ntree=$NTREE"
echo "reftable: $(stat -c%s reftable.bin) bytes"
echo "parameters: $PARAMS"

rc_all=0
for P in $PARAMS; do
    echo "=============================================================="
    echo "parameter $P  ($(date +%H:%M:%S))"
    # Long forms only: in abcranger -t is TREES and -j is threads (opposite of diyabc).
    "$BIN" --header headerRF.txt --reftable reftable.bin \
           --statobs statobs_fixed.txt \
           --output "estim_${P}" --parameter "$P" \
           --chosenscen "$SCEN" --noob "$NOOB" \
           --ntree "$NTREE" --threads "$NT" --noisecolumns 5 \
        > "estim_${P}.log" 2>&1
    rc=$?
    echo "rc=$rc"
    [ -s "estim_${P}.predictions" ] && cat "estim_${P}.predictions"
    [ "$rc" -ne 0 ] && rc_all=$rc
done
echo "done $(date +%H:%M:%S) rc_all=$rc_all"
exit $rc_all
