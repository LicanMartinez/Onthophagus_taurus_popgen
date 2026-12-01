#!/bin/bash
# gone_boot.slurm  Bootstrap over individuals for the canonical GONE trajectory (3 cM/Mb, noX).
#
# Each replicate resamples the individuals of a range WITH replacement (same n), renames
# the copies so no two rows share an ID, and reruns GONE with the canonical settings.
# gone_boot_summary.R takes per-generation 5/50/95 % quantiles over the replicates.
# Captures sampling error over individuals only; the recombination-rate uncertainty
# (the dominant one) is NOT included.
#
# Inputs: $ROOT/prep/{Australia,USA}.{ped,map}  (same prep as gone_calib.slurm)
# Output: $ROOT/out_boot/Output_Ne_<POP>_b<NNN>, <tag>.run.log, verify.tsv
#
# Packing: 2 pops x NBOOT single-thread runs, 64 at a time. Calibration runs took
# ~6.5 min (USA, 1 thread) and ~2 min (Australia): 2 x 100 runs ~ 850 CPU-min / 64
# ~ 15-25 min wall, so Serafin `short` (1 h cap).
#
#   sbatch --export=ALL,ROOT=$HOME/ccad_jobs/ot_gone_noX gone_boot.slurm

#SBATCH --job-name=ot_gone_boot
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

ROOT=${ROOT:-$HOME/ccad_jobs/ot_gone_noX}
GONE_SRC=${GONE_SRC:-$HOME/bruderatus_hortorum/software/GONE/Linux}
PREP="$ROOT/prep"
FRAC=${FRAC:-0.8}
OUT="$ROOT/out_sub${FRAC/0./}"
WORKBASE="/scratch/$SLURM_JOB_ID"
CMMB=${CMMB:-3}
NBOOT=${NBOOT:-100}
DEMES=${DEMES:-"Australia USA"}

mkdir -p "$OUT" "$WORKBASE"
[ -x "$GONE_SRC/PROGRAMMES/GONE" ] || { echo "ERROR: no GONE build at $GONE_SRC" >&2; exit 1; }

run_one() {
    local DEME="$1" B="$2"
    local TAG; TAG=$(printf '%s_b%03d' "$DEME" "$B")
    local W="$WORKBASE/$TAG"
    rm -rf "$W"; mkdir -p "$W"
    cp -r "$GONE_SRC/." "$W/"
    # subsample FRAC of the rows WITHOUT replacement (seeded by replicate). Resampling
    # with replacement was tried first (job 434733) and breaks GONE: duplicated
    # individuals flatten the Australian trajectory at ~3.5 M.
    local SEED=$(( B + 100000 * $([ "$DEME" = USA ] && echo 1 || echo 0) ))
    awk -v frac="$FRAC" -v seed="$SEED" 'BEGIN { srand(seed) }
        { row[NR] = $0 }
        END { n = NR; m = int(frac * n + 0.5)
              for (i = n; i > 1; i--) { k = int(rand() * i) + 1; t = row[i]; row[i] = row[k]; row[k] = t }
              for (i = 1; i <= m; i++) print row[i] }' "$PREP/$DEME.ped" > "$W/$TAG.ped"
    cp "$PREP/$DEME.map" "$W/$TAG.map"
    sed -i 's/\r$//' "$W/script_GONE.sh" "$W/INPUT_PARAMETERS_FILE" "$W"/PROGRAMMES/*.sh
    chmod +x "$W/script_GONE.sh" "$W"/PROGRAMMES/* 2>/dev/null || true
    sed -i 's|GONEparallel.sh -hc \$hc outfileLD \$REPS$|GONEparallel.sh -hc $hc outfileLD $REPS $threads|' "$W/script_GONE.sh"
    grep -q 'outfileLD \$REPS \$threads' "$W/script_GONE.sh" || { echo "$TAG threads-patch-failed"; return 1; }
    sed -i -E "s/^cMMb=[^ ]*/cMMb=${CMMB}/; s/^PHASE=[^ ]*/PHASE=2/; s/^maxNCHROM=[^ ]*/maxNCHROM=-99/; s/^threads=[^ ]*/threads=1/" \
        "$W/INPUT_PARAMETERS_FILE"
    ( cd "$W" && bash script_GONE.sh "$TAG" ) > "$OUT/$TAG.run.log" 2>&1 || true
    [ -f "$W/Output_Ne_$TAG" ] && cp "$W/Output_Ne_$TAG" "$OUT/"
    local NCHR NCM
    NCHR=$(tail -n 1 "$PREP/$DEME.map" | cut -f1)
    NCM=$(grep -c "cM per Mb" "$W/OUTPUT_$TAG" 2>/dev/null || true)
    if [ -s "$OUT/Output_Ne_$TAG" ] && [ "${NCM:-0}" = "$NCHR" ]; then
        printf '%s\tOK\t%s/%s\n' "$TAG" "$NCM" "$NCHR"
    else
        printf '%s\tFAIL\t%s/%s\n' "$TAG" "${NCM:-0}" "$NCHR"
    fi
    rm -rf "$W"
}
export -f run_one
export WORKBASE GONE_SRC PREP OUT CMMB FRAC

echo "Start $(date)  node $(hostname)  cM/Mb=$CMMB  NBOOT=$NBOOT"
# USA first: the long runs start early so the tail is short ones
for D in $(echo $DEMES | tr ' ' '\n' | sort -r); do for B in $(seq 1 "$NBOOT"); do echo "$D $B"; done; done |
    xargs -P 64 -L 1 bash -c 'run_one "$0" "$1"' | sort > "$OUT/verify.tsv"
echo "OK runs: $(grep -c $'\tOK\t' "$OUT/verify.tsv" || true) / $(wc -l < "$OUT/verify.tsv")"
echo "End $(date)"
