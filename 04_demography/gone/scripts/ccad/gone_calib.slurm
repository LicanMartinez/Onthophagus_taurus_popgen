#!/bin/bash
# gone_calib.slurm  GONE cM/Mb calibration grid (D2 reopened, calibrated by ABC).
#
# Same run_one() as gone_subpops.slurm, but over a FINE cM/Mb grid on the two
# aggregated invaded ranges: Australia and USA x cM/Mb 1.00..6.00 step 0.25 =
# 42 independent GONE runs packed on one Serafin node (1 thread each; GONE does
# not scale past min(threads, NCHR=9) in stage 1, so packing is the only way to
# use the node). gone_calib.R then dates the bottleneck in each run and picks the
# cM/Mb whose date matches the ABC founding times (R3 tiU, R2 ti).
#
# Inputs: the SAME $ROOT/prep/{Australia,USA}.{ped,map} that job 430750 used
#   (written by gone_subpops_prep_agg.sh), so the grid points 1.75/3.00/5.00 are
#   directly comparable with the 1.7/3/4.9 runs of 19b.
# Output: $ROOT/out_calib/{Output_Ne,Output_d2,OUTPUT}_<POP>_cM<X>, <tag>.run.log, verify.tsv
#
# Runtime: 430750 ran 6 aggregated runs in 1 min 47 s; 42 single-thread runs fit
# in Serafin `short` (1 h cap), which starts immediately while `multi` queues days.
#
#   sbatch gone_calib.slurm

#SBATCH --job-name=ot_gone_calib
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=0-00:55:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail

ROOT=${ROOT:-$HOME/ccad_jobs/ot_gone19b}
GONE_SRC=${GONE_SRC:-$HOME/bruderatus_hortorum/software/GONE/Linux}
PREP="$ROOT/prep"
OUT="$ROOT/out_calib"
WORKBASE="/scratch/$SLURM_JOB_ID"
THREADS=1
CMMBS=${CMMBS:-$(seq 1 0.25 6 | tr '\n' ' ')}
DEMES=${DEMES:-"Australia USA"}

mkdir -p "$OUT" "$WORKBASE"
[ -x "$GONE_SRC/PROGRAMMES/GONE" ] || { echo "ERROR: no GONE build at $GONE_SRC" >&2; exit 1; }

run_one() {
    local DEME="$1" CMMB="$2"
    local TAG="${DEME}_cM${CMMB}" W="$WORKBASE/${DEME}_cM${CMMB}"
    rm -rf "$W"; mkdir -p "$W"
    cp -r "$GONE_SRC/." "$W/"
    cp "$PREP/$DEME.ped" "$W/$TAG.ped"; cp "$PREP/$DEME.map" "$W/$TAG.map"
    sed -i 's/\r$//' "$W/script_GONE.sh" "$W/INPUT_PARAMETERS_FILE" "$W"/PROGRAMMES/*.sh
    chmod +x "$W/script_GONE.sh" "$W"/PROGRAMMES/* 2>/dev/null || true
    # stage 2 ignores $threads unless patched (gone skill SS3) -- essential when packing
    sed -i 's|GONEparallel.sh -hc \$hc outfileLD \$REPS$|GONEparallel.sh -hc $hc outfileLD $REPS $threads|' "$W/script_GONE.sh"
    grep -q 'outfileLD \$REPS \$threads' "$W/script_GONE.sh" || { echo "$TAG threads-patch-failed"; return 1; }
    sed -i -E "s/^cMMb=[^ ]*/cMMb=${CMMB}/; s/^PHASE=[^ ]*/PHASE=2/; s/^maxNCHROM=[^ ]*/maxNCHROM=-99/; s/^threads=[^ ]*/threads=${THREADS}/" \
        "$W/INPUT_PARAMETERS_FILE"
    ( cd "$W" && bash script_GONE.sh "$TAG" ) > "$OUT/$TAG.run.log" 2>&1 || true
    for f in Output_Ne_$TAG Output_d2_$TAG OUTPUT_$TAG; do
        [ -f "$W/$f" ] && cp "$W/$f" "$OUT/"
    done
    local NCHR NCM
    NCHR=$(tail -n 1 "$PREP/$DEME.map" | cut -f1)
    NCM=$(grep -c "cM per Mb" "$W/OUTPUT_$TAG" 2>/dev/null || true)
    if [ -s "$OUT/Output_Ne_$TAG" ] && [ "${NCM:-0}" = "$NCHR" ]; then
        printf '%s\tOK\t%s/%s\n' "$TAG" "$NCM" "$NCHR"
    else
        printf '%s\tFAIL\t%s/%s\n' "$TAG" "${NCM:-0}" "$NCHR"
    fi
}
export -f run_one
export WORKBASE GONE_SRC PREP OUT THREADS

NRUN=$(( $(echo $DEMES | wc -w) * $(echo $CMMBS | wc -w) ))
THREADS=$(( 64 / NRUN )); [ "$THREADS" -ge 1 ] || THREADS=1; [ "$THREADS" -le 9 ] || THREADS=9
export THREADS
echo "Start $(date)  node $(hostname)"
for C in $CMMBS; do for D in $DEMES; do echo "$D $C"; done; done |
    xargs -P "$NRUN" -L 1 bash -c 'run_one "$0" "$1"' | sort >> "$OUT/verify.tsv"
cat "$OUT/verify.tsv"
echo "OK runs: $(grep -c $'\tOK\t' "$OUT/verify.tsv" || true) / $NRUN"
echo "End $(date)"
