#!/bin/bash
# abc_postcheck.slurm  STEP 3 of the canonical per-round ABC pipeline:
#                         POSTERIOR-PREDICTIVE CHECK BY PROXY.
# Revision item G2.3. See admin_docs/notes_wp3_abc_state.md section 6.1/6.3.
#
# DIYABC-RF has no native posterior check, so this run's PRIOR check is read as
# one: a header holding the WINNING SCENARIO ALONE is built with the priors of
# the identified parameters replaced by the 90% intervals that step 2 returned,
# a small table is simulated, and its prior check is the answer.
#
# Drawing from a flat box over the interval rather than from the posterior's own
# density keeps parameter combinations the posterior calls near-impossible, so
# the check is HARDER than a true posterior check: a PASS is trustworthy, a
# failure is ambiguous.
#
# WHICH PRIORS GET NARROWED -- the refined rule (2026-08-31). NOT "NMAE < 1":
# R2's invasion time ti has NMAE 0.25 and a 90% CI covering 88% of its prior,
# so NMAE was small only because the prior was already narrow. The criterion is
# the CI WIDTH RELATIVE TO THE PRIOR WIDTH, on the prior's own scale -- log for
# LU, linear for UN -- with anything at or below ~70% counted as identified.
# Narrowing an unidentified parameter imposes a constraint the data never
# supported and makes adequacy WORSE: R1 went to 8.0% that way, against 2.0%
# when only the identified ones were narrowed.
#
# NOT A CANONICAL RUN. This reference table must never feed a model choice.
#
# The single-scenario header is built by abc_build.py --only-scenario, never
# by hand: it filters the condition block to the conditions that scenario
# declares, and a hand-written one that keeps the others makes DRAW UNTIL spin
# forever on a parameter that was never declared -- a hang of the harness, not
# of the model, which has already produced a false positive here.
#
# BY-PRODUCT, DELIBERATE. BATCH is set large so DIYABC's
# first_records_of_the_reference_table_1.txt holds a usable text dump of the
# posterior draws -- that file IS layer 2 of the LDA adequacy plot, so the plot
# costs no extra simulation. See admin_docs/notes_wp3_abc_lda_plot.md.

#SBATCH --job-name=ot_abc_postchk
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
set -u

ROOT=${ROOT:-$HOME/ccad_jobs/ot_abc}
STAGE=${STAGE:-R2}
SCEN=${SCEN:-1}
SRC=${SRC:-$ROOT/out_ot_abc_R2/$STAGE}      # where the .snp for this stage lives
DIR=${DIR:-$ROOT/postcheck_${STAGE}_S${SCEN}}
DIYABC=${DIYABC:-$ROOT/bin/diyabc}
PYTHON=${PYTHON:-/usr/bin/python3}
NT=${SLURM_CPUS_PER_TASK:-32}
NREF=${NREF:-10000}     # enough to resolve a 2.5% tail; a check, not a table
BATCH=${BATCH:-2000}    # also the size of the text dump the LDA plot reuses

# Winners the stage is conditioned on, and the posterior intervals to impose.
# Defaults are R2 scenario 1 as estimated by job 297690 on Mulatona: the four
# parameters whose 90% CI is at or under ~42% of the prior width, plus rs at
# 66%. ti (89%), tb (92%), N4 (83%), tm1 (91%) and tm2 (78%) stay WIDE.
WINNERS=${WINNERS:-"--winner R1=4"}
PRIORS=${PRIORS:-'--prior Nb=114,1731 --prior N1=5128.8,61822.7 --prior N2=4834,86497.7 --prior N3=23967.5,97630.8 --prior rs=0.4939,0.9584'}

mkdir -p "$DIR"
echo "host=$(hostname) threads=$NT stage=$STAGE scenario=$SCEN nref=$NREF batch=$BATCH"

echo "=== 0. header (single scenario, posterior priors) ==="
"$PYTHON" "$ROOT/abc_build.py" --design "$ROOT/design.json" --stage "$STAGE" \
    --outdir "$DIR/build" $WINNERS --only-scenario "$SCEN" $PRIORS || exit 1
cp -f "$DIR/build/$STAGE/headerRF.txt" "$DIR/"
cp -f "$SRC"/*.snp "$DIR/"
rm -rf "$DIR/build" "$DIR"/reftable.bin "$DIR"/RNG_state_*.bin \
       "$DIR"/first_records_of_the_reference_table_*.txt
echo "--- priors in force ---"
sed -n '/historical parameters/,/DRAW UNTIL/p' "$DIR/headerRF.txt"

echo "=== 1. seed init ==="
"$DIYABC" -p "$DIR/" -n "t:$NT" > "$DIR/seed_init.log" 2>&1; echo "  exit=$?"

echo "=== 2. reference table ==="
"$DIYABC" -p "$DIR/" -r "$NREF" -g "$BATCH" -m -t "$NT" \
    > "$DIR/reftable_run.log" 2>&1
echo "  exit=$?"
# The record count lives on line 2 of reftable.log and it is the only honest one.
nrec=$(sed -n '2{s/^[[:space:]]*\([0-9][0-9]*\)[[:space:]]*$/\1/p;}' \
       "$DIR/reftable.log" 2>/dev/null)
echo "  records=${nrec:-0} (asked $NREF)"
if [ "${nrec:-0}" -lt "$NREF" ]; then
    echo "  INCOMPLETE -- the check would be computed on a short table"
    tail -20 "$DIR/reftable_run.log"
fi

echo "=== 3. prior check, READ AS POSTERIOR CHECK ==="
"$DIYABC" -p "$DIR/" -d "a:pl" -t "$NT" > "$DIR/prior_check.log" 2>&1
echo "  exit=$?  lines=$(wc -l < "$DIR/prior_check.log")"

# The p-values run 0 to 1 and are NOT folded, so the criterion is TWO-TAILED.
# Counting one tail undercounts by about half; that error stood for two rounds.
echo "=== verdict ==="
sed 's/([^)]*)//g' "$DIR/prior_check.log" | awk '
    NF==2 && $2 ~ /^[01]\.[0-9]+$/ {
        n++; if ($2 < 0.025 || $2 > 0.975) { bad++; printf "  OUT  %-14s p=%s\n", $1, $2 }
    }
    END { printf "\n  %d of %d statistics outside the 95%% interval = %.1f%% (nominal 5%%)\n",
                 bad, n, 100*bad/n }'

echo "=== LDA layer-2 dump ==="
d=$(ls "$DIR"/first_records_of_the_reference_table_*.txt 2>/dev/null | head -1)
if [ -n "$d" ]; then
    head -1 "$d" > "$DIR/refstats_S${SCEN}.txt"
    for f in "$DIR"/first_records_of_the_reference_table_*.txt; do
        tail -n +2 "$f" >> "$DIR/refstats_S${SCEN}.txt"
    done
    echo "  $DIR/refstats_S${SCEN}.txt ($(($(wc -l < "$DIR/refstats_S${SCEN}.txt") - 1)) records)"
else
    echo "  no text dump written (raise BATCH)"
fi
echo "done."
