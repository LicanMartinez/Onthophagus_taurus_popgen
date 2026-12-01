#!/bin/bash
# abc_lda_dump.sh  Text dumps of simulated summary statistics, for the LDA
#                     model-adequacy plot (abc_lda_plot.R).
#
# WHY THIS EXISTS. abcranger writes LDA SCORES (modelchoice_out.lda) but never
# the LOADINGS, so nothing new can be projected onto its axes -- and the plot
# needs three things on ONE set of axes: the prior cloud of every scenario, the
# posterior cloud of the winner, and the observed dataset. The posterior cloud
# comes from a different DIYABC run than the prior cloud, so abcranger's axes
# cannot carry it. The fix is to stop borrowing axes and fit the LDA in R, which
# needs the raw summary statistics as text. That is what this produces.
#
# HOW DIYABC IS MADE TO EMIT TEXT. It writes
# `first_records_of_the_reference_table_<k>.txt` on the k-th Simulate run,
# holding the first `-g` records of that run WITH a column-name header:
# scenario number, every drawn parameter, every summary statistic.
#
# ONE SCENARIO PER DUMP, AND THAT IS NOT OPTIONAL. DIYABC writes a parameter a
# scenario does not use as an EMPTY field. A trailing unused parameter falls off
# the end harmlessly, but a MIDDLE one shifts every later column left, so in a
# six-scenario dump the statistic named in the header is not the statistic in
# the column -- silently, and differently per row. Emitting one scenario at a
# time through `abc_build.py --only-scenario` makes every row in a file
# declare the same parameters, so the header is honest. That flag also filters
# the condition block to the conditions the scenario declares, which is what
# keeps a hand-written single-scenario header from hanging DRAW UNTIL on a
# parameter that was never declared.
#
# IT NEVER TOUCHES THE CANONICAL TABLE. Each dump is a fresh project directory
# with its own header and no reftable.bin. Growing the real reftable.bin would
# silently change the table the model choice was computed from and nothing
# downstream checks for that. A fresh independent draw is what fitting a
# discriminant wants anyway: the axes are a property of the model set, not of
# one particular table.
#
# Usage (WSL or cluster), from the directory holding bin/ and the scripts:
#   bash abc_lda_dump.sh --stage R2 --winner R1=4 --nscen 6 \
#        --src out_ot_abc_R2/R2 --out lda/R2_prior [--nper 2000] [--threads 32]
#
#   # posterior side: the winner alone, priors replaced by its 90% intervals
#   bash abc_lda_dump.sh --stage R2 --winner R1=4 --only 1 \
#        --src out_ot_abc_R2/R2 --out lda/R2_post \
#        --prior "tm1=517,2449" --prior "Nb=114,1731"
#
# Output: <out>/refstats_S<k>.txt, one per scenario, each with its own header
#         row. abc_lda_plot.R globs them and intersects the column sets.

set -euo pipefail

STAGE=R2; WINNERS=(); NSCEN=0; ONLY=""; SRC=""; OUT=""
NPER=2000; NBATCH=1; NT=${SLURM_CPUS_PER_TASK:-8}; PRIORS=()
DESIGN=${DESIGN:-design.json}
ROOT="$(cd "$(dirname "$0")" && pwd)"
DIYABC=${DIYABC:-$ROOT/bin/diyabc}
BUILD=${BUILD:-$ROOT/abc_build.py}
PYTHON=${PYTHON:-$(command -v python3)}

while [ $# -gt 0 ]; do
    case "$1" in
        --stage)   STAGE=$2; shift 2 ;;
        --winner)  WINNERS+=(--winner "$2"); shift 2 ;;
        --nscen)   NSCEN=$2; shift 2 ;;
        --only)    ONLY=$2; shift 2 ;;
        --src)     SRC=$2; shift 2 ;;
        --out)     OUT=$2; shift 2 ;;
        --nper)    NPER=$2; shift 2 ;;
        --nbatch)  NBATCH=$2; shift 2 ;;
        --threads) NT=$2; shift 2 ;;
        --prior)   PRIORS+=(--prior "$2"); shift 2 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

[ -n "$SRC" ] && [ -n "$OUT" ] || { echo "--src and --out are required" >&2; exit 2; }
[ -x "$DIYABC" ] || { echo "no diyabc binary at $DIYABC" >&2; exit 127; }
[ -f "$SRC"/*.snp ] 2>/dev/null || true

# Which scenarios to dump: one specific one, or 1..NSCEN.
if [ -n "$ONLY" ]; then SCENS=("$ONLY")
elif [ "$NSCEN" -gt 0 ]; then SCENS=($(seq 1 "$NSCEN"))
else echo "give either --only K or --nscen N" >&2; exit 2; fi

mkdir -p "$OUT"

for k in "${SCENS[@]}"; do
    d="$OUT/S$k"
    rm -rf "$d"; mkdir -p "$d"

    # Header for scenario k alone, with any posterior priors applied.
    "$PYTHON" "$BUILD" --design "$DESIGN" --stage "$STAGE" --outdir "$d/build" \
        "${WINNERS[@]}" --only-scenario "$k" "${PRIORS[@]+"${PRIORS[@]}"}"
    cp -f "$d/build/$STAGE/headerRF.txt" "$d/"
    cp -f "$SRC"/*.snp "$d/"
    rm -rf "$d/build"

    echo "--- scenario $k: $((NPER * NBATCH)) records ---"
    "$DIYABC" -p "$d/" -n "t:$NT" > "$d/seed_init.log" 2>&1
    for b in $(seq 1 "$NBATCH"); do
        "$DIYABC" -p "$d/" -r "$((NPER * b))" -g "$NPER" -m -t "$NT" \
            >> "$d/dump_run.log" 2>&1
        echo "    batch $b/$NBATCH -> $(sed -n 2p "$d/reftable.log") records"
    done

    first=$(ls "$d"/first_records_of_the_reference_table_*.txt 2>/dev/null | head -1)
    [ -n "$first" ] || { echo "scenario $k: DIYABC wrote no dump" >&2; exit 1; }
    head -1 "$first" > "$OUT/refstats_S$k.txt"
    for f in "$d"/first_records_of_the_reference_table_*.txt; do
        tail -n +2 "$f" >> "$OUT/refstats_S$k.txt"
    done
    # The dump's own scenario column is 1 inside a single-scenario header, so
    # the TRUE scenario number has to be restored or every file would claim to
    # be scenario 1 and the LDA would have a single class.
    awk -v k="$k" 'NR==1 {print; next} {$1=k; print}' OFS='\t' \
        "$OUT/refstats_S$k.txt" > "$OUT/.tmp" && mv "$OUT/.tmp" "$OUT/refstats_S$k.txt"
    echo "    wrote $OUT/refstats_S$k.txt ($(($(wc -l < "$OUT/refstats_S$k.txt") - 1)) records)"
    # observed statistics of this .snp (needed when the .snp is not a canonical round's, e.g. one Australian deme)
    cp -f "$d/statobs.txt" "$OUT/statobs_S$k.txt" 2>/dev/null || true
    rm -rf "$d"
done

echo "done: $(ls "$OUT"/refstats_S*.txt | wc -l) scenario dumps in $OUT"
