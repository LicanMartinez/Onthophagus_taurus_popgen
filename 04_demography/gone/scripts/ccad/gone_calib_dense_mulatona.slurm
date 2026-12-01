#!/bin/bash
# gone_calib_dense_mulatona.slurm  Densify the noX cM/Mb calibration grid (2026-10-26).
#
# Same run_one() and settings as gone_calib.slurm (job 432401, calib_noX: PHASE=2,
# hc=0.05, REPS=40, shipped defaults otherwise, chr8 excluded in prep, chr5 kept),
# same inputs (Serafin ~/ccad_jobs/ot_gone_noX/prep/{Australia,USA}.{ped,map}, copied
# byte-identical, md5 checked), only the rates change: the midpoints 1.875..4.875
# step 0.25 inside the coleopteran range plotted in Fig S9 (1.7-4.9).
# 13 rates x 2 ranges = 26 single-thread runs on one Mulatona node (Serafin was full).
# GONE rebuilt from CODES_LINUX on the Mulatona login node (see below).
#
#   ROOT=~/ccad_jobs/ot_gone_noX_dense; cd $ROOT && sbatch gone_calib_dense_mulatona.slurm
# Output: $ROOT/out_calib/{Output_Ne,Output_d2,OUTPUT}_<POP>_cM<X>, verify.tsv

#SBATCH --job-name=ot_gone_caldense
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=26
#SBATCH --time=0-00:50:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail

ROOT=${ROOT:-$HOME/ccad_jobs/ot_gone_noX_dense}
SRC="$ROOT/GONE"
PREP="$ROOT/prep"
OUT="$ROOT/out_calib"
WORKBASE="/scratch/$SLURM_JOB_ID"; mkdir -p "$WORKBASE" 2>/dev/null || WORKBASE="$ROOT/work_$SLURM_JOB_ID"
CMMBS=${CMMBS:-$(seq 1.875 0.25 4.875 | tr '\n' ' ')}
DEMES=${DEMES:-"Australia USA"}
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
    xargs -P "$NRUN" -L 1 bash -c 'run_one "$0" "$1"' | sort >> "$OUT/verify.tsv"
cat "$OUT/verify.tsv"
echo "OK runs: $(grep -c $'\tOK\t' "$OUT/verify.tsv" || true) / $NRUN"
echo "End $(date)"
