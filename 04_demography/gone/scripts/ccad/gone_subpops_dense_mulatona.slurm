#!/bin/bash
# gone_subpops_dense_mulatona.slurm  GONE per deme on the core rate grid (2026-10-27).
#
# Same run_one() as gone_calib_dense_mulatona.slurm (PHASE=2, hc=0.05, REPS=40), but on
# the noX_no5 per-deme inputs (chr8 = X and chr5 inversion excluded, gone.sh GONE_NO5=1):
# Australia_East (18), Australia_WestCanberra (20, pooled after RADpainter; prep with
# GONE_SAMPLES_DIR=04_demography/gone/files/deme_pools) and USA (103), rates 2.0-3.7 by 0.1.
# 18 rates x 3 = 54 single-thread runs, xargs-limited to the node's cores.
#
#   ROOT=~/ccad_jobs/ot_gone_subdense; cd $ROOT && sbatch gone_subpops_dense_mulatona.slurm
# Output: $ROOT/out_calib/{Output_Ne,Output_d2,OUTPUT}_<POP>_cM<X>, verify.tsv
#SBATCH --job-name=ot_gone_subdense
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=0-00:50:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail

ROOT=${ROOT:-$HOME/ccad_jobs/ot_gone_subdense}
SRC="$ROOT/GONE"
PREP="${PREP:-$ROOT/prep}"
OUT="${OUT:-$ROOT/out_calib}"
WORKBASE="/scratch/$SLURM_JOB_ID"; mkdir -p "$WORKBASE" 2>/dev/null || WORKBASE="$ROOT/work_$SLURM_JOB_ID"
CMMBS=${CMMBS:-$(seq 2.0 0.1 3.7 | tr '\n' ' ')}
DEMES=${DEMES:-"Australia_East Australia_WestCanberra USA"}
mkdir -p "$OUT" "$WORKBASE"

# --- GONE binaries: built on the LOGIN node (compute nodes have neither gcc nor glibc
# headers; jobs 300387/300388 died compiling), dynamic, from CODES_LINUX into $SRC/built:
#   cd $ROOT/GONE/CODES_LINUX; mkdir ../built; /usr/bin/gcc -o ../built/<p> -w -O <p>.c genlib.c -lm
#   (x3), /usr/bin/g++ -std=gnu++0x -o ../built/<p> <p>.cpp (GONE, GONEaverage)
GONE_SRC="$WORKBASE/GONE_Linux"; BUILD="$SRC/built"
rm -rf "$GONE_SRC"; cp -r "$SRC/Linux/." "$GONE_SRC/"
NB=$(ls "$BUILD" | wc -l); echo "built $NB/5 programmes"; [ "$NB" = 5 ] || exit 1
cp "$BUILD"/* "$GONE_SRC/PROGRAMMES/"
cd "$ROOT"

run_one() {
    local DEME="$1" CMMB="$2"
    local TAG="${DEME}_cM${CMMB}" W="$WORKBASE/${DEME}_cM${CMMB}"
    rm -rf "$W"; mkdir -p "$W"
    cp -r "$GONE_SRC/." "$W/"
    cp "$PREP/$DEME.ped" "$W/$TAG.ped"; cp "$PREP/$DEME.map" "$W/$TAG.map"
    sed -i 's/\r$//' "$W/script_GONE.sh" "$W/INPUT_PARAMETERS_FILE" "$W"/PROGRAMMES/*.sh
    chmod +x "$W/script_GONE.sh" "$W"/PROGRAMMES/* 2>/dev/null || true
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
NRUN=$(( $(echo $DEMES | wc -w) * $(echo $CMMBS | wc -w) ))
THREADS=1
export WORKBASE GONE_SRC PREP OUT THREADS
echo "Start $(date)  node $(hostname)  runs $NRUN"
for C in $CMMBS; do for D in $DEMES; do echo "$D $C"; done; done |
    xargs -P "${SLURM_CPUS_PER_TASK:-32}" -L 1 bash -c 'run_one "$0" "$1"' | sort >> "$OUT/verify.tsv"
cat "$OUT/verify.tsv"
echo "OK runs: $(grep -c $'\tOK\t' "$OUT/verify.tsv" || true) / $NRUN"
echo "End $(date)"
