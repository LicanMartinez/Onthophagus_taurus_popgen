#!/bin/bash
# abc_groups_R4.sh  The conditional sub-rounds of R4, as RESTRICTED forests over
# a reference table that ALREADY EXISTS. No simulation.
#
# WHY THIS SCRIPT EXISTS. Once external sources leave R4's menu (R2 settled the
# source of Australia: Italy alone, posterior 0.876, ghost voted 0.000, no
# admixture), the per-deme sub-rounds stop being separate rounds. "Where did
# West come from, with East and Canberra held at Italy" is not a new model set
# -- it is three of the sixteen topologies R4.1 already simulates, each with its
# full 20000 records. Same for every other sub-round, and for R4.3's
# cycle-pruned menus. So the whole R4 program is ONE reference table read
# several ways.
#
# abcranger's --groups takes a ';'-separated list of model groups (','-separated
# scenario numbers within a group) and DROPS every scenario not listed. Each
# sub-round therefore asks for one scenario per group, which is an ordinary
# k-class model choice over a subset of the table.
#
# WHAT THE OUTPUT MEANS. Every posterior here is CONDITIONAL on the background
# the sub-round freezes, exactly as R2's posterior is conditional on R1's
# winner. Cite it that way. In particular R4.3 fixes the direction of the arrows
# it is not asking about, so it CANNOT test which deme was the beachhead -- it
# checks that R4.2's configuration is a fixed point, nothing more.
#
# Usage:
#   RUN=<dir with headerRF.txt reftable.bin statobs_fixed.txt> \
#     ./abc_groups_R4.sh name=1\;9\;13 [name=...]
#
# Env: OUT (default $RUN/groups), ABCRANGER, NTREE (1000), NT (0 = all cores),
#      NOISE (5), NOLINEAR (set to 1 to skip the LDA -- the .lda file is ~66 MB
#      per run and only the adequacy plot consumes it).
set -u

RUN="${RUN:?set RUN=<run directory>}"
[ -d "$RUN" ] || { echo "abc_groups_R4: no such directory: $RUN" >&2; exit 2; }
for f in headerRF.txt reftable.bin statobs_fixed.txt; do
    [ -s "$RUN/$f" ] || { echo "abc_groups_R4: $RUN/$f missing or empty" >&2; exit 2; }
done

OUT="${OUT:-$RUN/groups}"
ROOT="$(cd "$(dirname "$0")" && pwd)"
ABCRANGER="${ABCRANGER:-$ROOT/bin/abcranger}"
[ -x "$ABCRANGER" ] || { echo "abc_groups_R4: no abcranger at $ABCRANGER" >&2; exit 127; }
NTREE="${NTREE:-1000}"; NT="${NT:-0}"; NOISE="${NOISE:-5}"
LIN=""; [ "${NOLINEAR:-0}" = "1" ] && LIN="--nolinear"

# The reference table is the expensive, irreplaceable artefact here and every
# run below only reads it. Refuse to proceed if it looks truncated: the record
# count lives on line 2 of reftable.log and survives SIGKILL (R4w's table was
# silently clobbered from 160036 records down to 22272 by a restart, and nothing
# noticed until its size was compared against its own confusion matrix).
if [ -s "$RUN/reftable.log" ]; then
    nrec=$(sed -n '2{s/^[[:space:]]*\([0-9][0-9]*\)[[:space:]]*$/\1/p;}' "$RUN/reftable.log")
    echo "reference table: ${nrec:-unknown} records"
fi

mkdir -p "$OUT"
ok=0; bad=0
for spec in "$@"; do
    case "$spec" in *=*) ;; *) echo "abc_groups_R4: expected name=groups, got '$spec'" >&2; exit 2 ;; esac
    name="${spec%%=*}"; grp="${spec#*=}"
    d="$OUT/$name"; mkdir -p "$d"
    echo "=== $name : --groups '$grp' ==="
    ( cd "$RUN" && "$ABCRANGER" \
        --header headerRF.txt --reftable reftable.bin --statobs statobs_fixed.txt \
        --groups "$grp" --output "$d/modelchoice_out" \
        --ntree "$NTREE" --threads "$NT" --noisecolumns "$NOISE" $LIN \
    ) > "$d/abcranger.log" 2>&1
    rc=$?
    if [ $rc -ne 0 ] || [ ! -s "$d/modelchoice_out.predictions" ]; then
        echo "  FAILED (exit $rc) -- see $d/abcranger.log"; tail -5 "$d/abcranger.log"
        bad=$((bad + 1)); continue
    fi
    printf '%s\n' "$grp" > "$d/groups.txt"
    grep -i 'prior error rate' "$d/modelchoice_out.confusion" | sed 's/^/  /'
    sed -n '1,2p' "$d/modelchoice_out.predictions" | sed 's/^/  /'
    ok=$((ok + 1))
done
echo "abc_groups_R4: $ok succeeded, $bad failed"
[ $bad -eq 0 ]
