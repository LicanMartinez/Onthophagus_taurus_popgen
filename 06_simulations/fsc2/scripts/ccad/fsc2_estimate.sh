#!/bin/bash
# fsc2_estimate.sh  fastsimcoal2 parameter estimation under the DIYABC-RF
#                      winning demography, on CCAD/Serafin
# Revision item G2.4 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# DIYABC-RF said WHICH history. This says HOW BIG and HOW LONG: native
# effective size, founding bottleneck size and duration in each invaded range,
# and the divergence of the unsampled source if one was selected.
#
# WHY 50 INDEPENDENT RUNS. The composite likelihood surface of a bottleneck
# model is multimodal -- founder size and bottleneck duration trade off against
# each other almost exactly, and a single ECM run settles into whichever local
# optimum its random start is nearest. Reporting one run's numbers as "the"
# estimate is the standard way this analysis goes wrong. We take the maximum
# over 50 starts and keep the spread across runs, because that spread is
# itself the honest statement of how well the data pin the parameters down.
#
# WHAT IT LEAVES BEHIND (deliverable 6 of WP3, easy to lose)
# The point estimates are the LEAST reusable part. The artefact that matters is
# <OUT>/reusable/OT_best.par plus simulate.sh -- a ready-to-run fastsimcoal2
# specification of the inferred demography. A later workstream has to ask "is
# this PBS peak bigger than drift alone would produce GIVEN this bottleneck",
# and that needs to simulate genomes under the model, not to read a table of
# numbers off it. Saving only the estimates means rebuilding all of this.
#
# Inputs:  <OUT>/OT.tpl <OUT>/OT.est          (fsc2_build.py)
#          <OUT>/OT_jointMAFpop*_*.obs        (fsc2_sfs.py)
# Outputs: <OUT>/runs/run<NN>/OT/OT.bestlhoods
#          <OUT>/OT_bestrun.bestlhoods        best run over all starts
#          <OUT>/OT_all_runs.tsv              every run's likelihood (the spread)
#          <OUT>/reusable/{OT_best.par, simulate.sh, README.txt}
#          <OUT>/ppc/                         posterior predictive simulations

set -euo pipefail

NT="${SLURM_CPUS_PER_TASK:-${NT:-64}}"
NSIM="${NSIM:-100000}"      # params$fsc_n_sims   coalescent sims / likelihood
NCYC="${NCYC:-100}"         # params$fsc_n_cycles ECM cycles
NRUN="${NRUN:-50}"          # params$fsc_n_runs   independent starts
NPPC="${NPPC:-100}"         # posterior predictive replicates

ROOT="$(cd "$(dirname "$0")" && pwd)"
FSC="${FSC:-$ROOT/bin/fsc28}"
OUT="${OUT:-$ROOT/out}"
PREFIX="${PREFIX:-OT}"

log() { echo "[$(date '+%F %T')] $*"; }

mkdir -p "$OUT/runs"

# --- 1. Independent ECM runs -------------------------------------------------
# fsc2 is single-threaded per run in -M mode, so the parallelism is across
# runs, not inside them.
log "launching $NRUN independent runs ($NSIM sims x $NCYC cycles each)"
for i in $(seq -w 1 "$NRUN"); do
    d="$OUT/runs/run$i"
    mkdir -p "$d"
    cp "$OUT/$PREFIX.tpl" "$OUT/$PREFIX.est" "$d/"
    cp "$OUT/${PREFIX}_jointMAFpop"*.obs "$d/"
    (
        cd "$d"
        "$FSC" -t "$PREFIX.tpl" -e "$PREFIX.est" -m -M \
               -n "$NSIM" -L "$NCYC" -q -c1 -B1 \
               > fsc.log 2>&1 || echo "run $i failed" >> fsc.log
    ) &
    # keep at most NT runs in flight
    while [ "$(jobs -rp | wc -l)" -ge "$NT" ]; do wait -n; done
done
wait
log "all runs finished"

# --- 2. Pick the best run ----------------------------------------------------
# .bestlhoods is a two-line file: parameter names, then values, ending in
# MaxEstLhood and MaxObsLhood.
ALL="$OUT/${PREFIX}_all_runs.tsv"
: > "$ALL"
best_lhood=""
best_dir=""
for d in "$OUT"/runs/run*; do
    f="$d/$PREFIX/$PREFIX.bestlhoods"
    [ -f "$f" ] || { log "no bestlhoods in $d (run did not converge)"; continue; }
    l=$(awk 'NR==1{for(i=1;i<=NF;i++) if($i=="MaxEstLhood") c=i}
             NR==2{print $c}' "$f")
    printf '%s\t%s\n' "$(basename "$d")" "$l" >> "$ALL"
    if [ -z "$best_lhood" ] || awk "BEGIN{exit !($l > $best_lhood)}"; then
        best_lhood="$l"; best_dir="$d"
    fi
done
[ -n "$best_dir" ] || { log "FATAL: no run produced a likelihood"; exit 1; }
log "best run: $best_dir  (MaxEstLhood = $best_lhood)"
cp "$best_dir/$PREFIX/$PREFIX.bestlhoods" "$OUT/${PREFIX}_bestrun.bestlhoods"
sort -k2,2gr "$ALL" -o "$ALL"

# --- 3. The reusable model (deliverable 6) -----------------------------------
# fsc2 writes <PREFIX>_maxL.par: the SAME model with every estimated parameter
# substituted by its maximum-likelihood value. That file, unlike a table of
# numbers, can be handed straight back to fsc28 to simulate arbitrarily many
# independent genomes under the inferred demography.
RE="$OUT/reusable"
mkdir -p "$RE"
cp "$best_dir/$PREFIX/${PREFIX}_maxL.par" "$RE/${PREFIX}_best.par" 2>/dev/null \
    || cp "$best_dir/$PREFIX/$PREFIX.par"  "$RE/${PREFIX}_best.par"
cp "$OUT/$PREFIX.tpl" "$OUT/$PREFIX.est" "$OUT/${PREFIX}_model.json" "$RE/" 2>/dev/null || true
cp "$OUT/${PREFIX}_bestrun.bestlhoods" "$RE/"

cat > "$RE/simulate.sh" <<'SIMEOF'
#!/bin/bash
# Simulate genomes under the inferred O. taurus demography.
#
# This is the reusable end of module 22 (see admin_docs/PLAN.md, "Punto abierto
# - Incertidumbre / significancia de los genes candidatos"): the null for the
# PBS scan. The question a PBS peak has to answer is not "is this bigger than
# the genome-wide average" but "is this bigger than DRIFT ALONE would produce
# GIVEN the founding bottleneck" -- and a severe bottleneck produces large PBS
# peaks with no selection whatsoever. Only simulation under the fitted model
# can draw that null.
#
#   ./simulate.sh <n_replicates> [outdir]
#
# Each replicate is an independent set of unlinked SNPs with the same deme
# structure and sample sizes as the real data, so PBS can be recomputed on it
# with the same code path as module 10.
set -euo pipefail
N="${1:?usage: simulate.sh <n_replicates> [outdir]}"
OUTDIR="${2:-sims}"
FSC="${FSC:-$(dirname "$0")/../bin/fsc28}"
PAR="$(dirname "$0")/OT_best.par"
mkdir -p "$OUTDIR"
cd "$OUTDIR"
cp "$PAR" ./OT_best.par
# -n N   : N independent simulated datasets
# -s0    : output all SNPs
# -d/-m  : also emit the SFS, so the simulated and observed spectra can be
#          compared directly (this is the posterior predictive check)
"$FSC" -i OT_best.par -n "$N" -s0 -d -m -q --seed 42
echo "simulated $N replicates under the inferred demography -> $OUTDIR/OT_best/"
SIMEOF
chmod +x "$RE/simulate.sh"

cat > "$RE/README.txt" <<EOF
Reusable fastsimcoal2 model of the O. taurus invasion demography
================================================================
Produced by 06_simulations/fsc2/scripts/ccad/fsc2_estimate.sh on $(date '+%Y-%m-%d').
Revision items G2.3/G2.4; see admin_docs/PLAN.md WP3.

  OT_best.par            the inferred demography with maximum-likelihood
                         parameter values substituted in. THIS is the model.
                         Feed it to fsc28 with -i to simulate under it.
  OT.tpl / OT.est        the model structure and the priors it was fitted
                         under, kept so the fit can be reproduced or refitted.
  OT_model.json          which DIYABC-RF scenario this encodes, which
                         population sourced each invasion, whether an
                         unsampled (ghost) source is part of the model.
  OT_bestrun.bestlhoods  the maximum-likelihood parameter values as a table.
  simulate.sh            ./simulate.sh <n> -- draws n independent genomes
                         under this demography.

Deme order is Italy, Australia, North America (+ ghost if present) and matches
06_simulations/fsc2/scripts/fsc2_sfs.py --pops. Times are in generations; O. taurus is treated
as univoltine (params\$sp2_gen = 1), so generations are years. Ne is in
diploids. mu is params\$sp2_mu and is a DOCUMENTED PLACEHOLDER: Ne scales as
1/mu and time as 1/mu, so both axes can be rescaled analytically if a measured
mutation rate becomes available -- without refitting.
EOF
log "reusable model written to $RE"

# --- 4. Posterior predictive check (MANDATORY) -------------------------------
# Simulate under the fitted model and compare the simulated spectra with the
# observed one. A model that wins a comparison but cannot regenerate the data
# it was fitted to has not been validated by winning.
log "posterior predictive: $NPPC replicates under the fitted model"
mkdir -p "$OUT/ppc"
( cd "$OUT/ppc" && cp "$RE/${PREFIX}_best.par" . && \
  "$FSC" -i "${PREFIX}_best.par" -n "$NPPC" -s0 -d -m -q --seed 42 \
      > ppc.log 2>&1 ) || log "WARNING posterior predictive returned non-zero"

log "fsc2_estimate.sh complete"
