#!/bin/bash
# gone_subpops.slurm  GONE per deme (module 19b, D2 reopened) packed on one Serafin node.
#
# 9 demes x 3 cM/Mb (3 / 1.7 / 4.9) = 27 independent GONE runs, run concurrently
# with 2 threads each (54 of the 64 cores). GONE does not scale past
# min(threads, NCHR=9) in stage 1, so packing is the only way to use the node.
#
# Inputs (uploaded to $ROOT/prep/): <DEME>.{ped,map} written locally by
#   GONE_SET=subpops GONE_PREP_ONLY=1 bash 04_demography/gone/scripts/gone.sh
# GONE binaries: the build already validated on Serafin for B. ruderatus
#   (~/bruderatus_hortorum/software/GONE/Linux) -- the shipped static binaries
#   are not trusted here (gone skill SS4).
# Output: $ROOT/out/{Output_Ne,Output_d2,OUTPUT}_<DEME>_cM<X>, <tag>.run.log, verify.tsv
#
#   sbatch gone_subpops.slurm

#SBATCH --job-name=ot_gone19b
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=0-03:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail

ROOT=${ROOT:-$HOME/ccad_jobs/ot_gone19b}
GONE_SRC=${GONE_SRC:-$HOME/bruderatus_hortorum/software/GONE/Linux}
PREP="$ROOT/prep"
OUT="$ROOT/out"
WORKBASE="/scratch/$SLURM_JOB_ID"
THREADS=2
CMMBS="3 1.7 4.9"
DEMES=${DEMES:-"Australia_West Australia_East Australia_Canberra USA_Florida USA_east USA_midWest Spain France Italy Australia USA"}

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
