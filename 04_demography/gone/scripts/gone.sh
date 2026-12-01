#!/usr/bin/env bash
# gone.sh  Recent effective population size from the LD spectrum (WSL/Linux)
# -----------------------------------------------------------------------------
# Revision item G2.1a (Molecular Ecology). Reviewer 1 asked for SMC++, which is
# built for high-coverage whole genomes and is NOT applicable to sparse ddRADseq
# data. GONE is: it reads recent Ne (last ~100-200 generations) out of the LD
# spectrum, which is exactly the window the two invasions fall in (~1965-1975).
#
# Inputs:  00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.plink.{ped,map}
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/genic_ranges.txt   (module 17)
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries_Aus_USA_Italy.txt
# Outputs: 04_demography/gone/files/countries/Output_Ne_<POP>_cM<X>
#          04_demography/gone/files/countries/<POP>_cM<X>.run.log
#          04_demography/gone/files/countries/gone_snp_counts.tsv
#
# Run from .../Onthophagus (repo root), inside WSL:
#   bash 04_demography/gone/scripts/gone.sh
#   GONE_QUICK=1 bash 04_demography/gone/scripts/gone.sh    # smoke test: 1 population, REPS=5
#   GONE_SET=subpops bash 04_demography/gone/scripts/gone.sh   # module 19b: one run per DEME
#
# GONE_SET=subpops (module 19b, reopening decision D2). D2 discarded GONE at the
# country level. GONE assumes ONE panmictic population, and Australia and the
# USA are each three demes -- pooling them inflates LD (Wahlund), which GONE
# reads as small or erratic Ne. This mode runs the nine fsc2/DIYABC demes
# instead (samples from 00_shared_preProcessingAndAnalysis/01_data/popmaps/demes/samples_<GROUP>.txt, so module
# deme_popmaps.R must have run) and writes to 04_demography/gone/files/subpops/.
# The default (country) mode is untouched, so D2's results stay reproducible.
#
# TWO CHOICES WORTH KNOWING ABOUT
# 1. NO LD-PRUNING, NO ONE-SNP-PER-LOCUS. G1.1 introduces a pruned dataset for
#    the structure analyses, but GONE *consumes* the LD decay curve -- pruning it
#    away would destroy the very signal being measured. The mac1 set (all SNPs,
#    no MAF filter) is used deliberately.
# 2. cM/Mb IS A SENSITIVITY GRID, NOT A CONSTANT. O. taurus has no linkage map.
#    GONE's time axis scales inversely with cM/Mb, so the trajectory SHAPE and
#    the between-population comparison are robust while the absolute generation
#    numbers are not. The full 1.7 / 3 / 4.9 bracket runs for EVERY population,
#    so the uncertainty is shown on each trajectory rather than extrapolated
#    from one of them. See params$gone_cmmb_sens in config.R for the
#    provenance of each value (all measured in Coleoptera).
set -euo pipefail

ROOT="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
SW="/mnt/d/Lican/uni/Doctorado/Workspace/Bombus_popgen/0_SharedAnalysis/assets/software"
GONE_SRC="${SW}/GONE/Linux"
SCRATCH="/home/lican/ot_demog/gone"
OUT="${ROOT}/04_demography/gone/files/countries"

PED_BASE="${ROOT}/00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.plink"
GENIC="${ROOT}/00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/genic_ranges.txt"
POPMAP="${ROOT}/00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries_Aus_USA_Italy.txt"

# Chromosome-level scaffolds only, in a fixed order -> integer codes 1..9 (GONE
# requires numeric chromosome identifiers). Keep in sync with sf_chroms in
# project_tools/config.R; chr4/chr9 and the ScKx7SY_* scaffolds are too small.
CHROMS="chr1 chr2 chr3 chr5 Schr6 chr7 chr8 chr10 chr11"

# GONE_NO5=1 (2026-10-13): chr8 is the X (D6) and never enters GONE, which
# assumes diploid autosomes; GONE_NO5=1 also drops chr5, whose polymorphic
# inversion (native range) suppresses recombination and inflates long-range LD.
# Both variants write to their own OUT (suffix _noX / _noX_no5).
CHROMS=$(echo ${CHROMS} | sed 's/ chr8//')
GONE_SFX="_noX"
if [ "${GONE_NO5:-0}" = 1 ]; then CHROMS=$(echo ${CHROMS} | sed 's/ chr5//'); GONE_SFX="_noX_no5"; fi

# Keep in sync with params$gone_cmmb / gone_cmmb_sens / gone_pops (config.R).
POPS="Italy Australia USA"
CMMB_PRIMARY="3"
CMMB_SENS="1.7 4.9"

# Keep in sync with params$gone_subpops (config.R).
GONE_SUBPOPS="Australia_West Australia_East Australia_Canberra USA_Florida USA_east USA_midWest Spain France Italy Australia USA"
# GONE_SAMPLES_DIR (2026-10-27): read samples_<POP>.txt from elsewhere, for pooled demes that are not
# in the shared popmaps (Australia_WestCanberra: 04_demography/gone/files/deme_pools/)
SAMPLES_DIR="${GONE_SAMPLES_DIR:-${ROOT}/00_shared_preProcessingAndAnalysis/01_data/popmaps/demes}"

SET="${GONE_SET:-countries}"
case "${SET}" in
    countries) ;;
    subpops)
        POPS="${GONE_SUBPOPS}"
        OUT="${ROOT}/04_demography/gone/files/subpops"
        SCRATCH="/home/lican/ot_demog/gone_subpops"
        echo "SUBPOPS mode: one GONE run per deme -> ${OUT}" ;;
    *) echo "ERROR: GONE_SET must be 'countries' or 'subpops' (got '${SET}')" >&2; exit 2 ;;
esac
# GONE_POPS / GONE_CMMB (2026-10-24): run only these populations at only this cM/Mb (e.g. the Australian demes at
# 1.25 for Figure 4: GONE_SET=subpops GONE_POPS="Australia_West Australia_East Australia_Canberra" GONE_CMMB=1.25)
[ -n "${GONE_POPS:-}" ] && POPS="${GONE_POPS}"
[ -n "${GONE_CMMB:-}" ] && { CMMB_PRIMARY="${GONE_CMMB}"; CMMB_SENS=""; }
OUT="${OUT}${GONE_SFX}"
SCRATCH="${SCRATCH}${GONE_SFX}"

# Diagnostic toggle: GONE_ALLSITES=1 keeps genic SNPs, raising marker density
# ~6-8x (168k target SNPs vs 21-29k after the non-genic filter). GONE integrates
# LD over c <= 0.05 and assumes DENSE markers; ddRAD SNPs are already clustered
# within loci separated by large gaps, so the neutral filter may be emptying the
# short-c bins that inform recent Ne. Outputs go to a separate directory so the
# neutral-set results are never overwritten.
ALLSITES="${GONE_ALLSITES:-0}"
if [ "${ALLSITES}" = "1" ]; then
    OUT="${OUT}_allsites"
    SCRATCH="${SCRATCH}_allsites"
    echo "ALLSITES mode: genic SNPs RETAINED (density diagnostic) -> ${OUT}"
fi

QUICK="${GONE_QUICK:-0}"
if [ "${QUICK}" = "1" ]; then
    POPS="Italy"; CMMB_SENS=""; echo "QUICK mode: ${POPS} only, REPS=5"
fi

mkdir -p "${OUT}" "${SCRATCH}"

# ── Pre-flight ───────────────────────────────────────────────────────────────
# Use the static plink1.9 from the shared software tree, NOT whatever is on
# PATH: this WSL has plink installed as a snap, and snap needs a systemd user
# session that WSL does not reliably provide ("cannot preserve mount namespace
# ... unexpected eof from helper process"). It fails intermittently, which is
# the worst possible behaviour inside an unattended overnight batch.
PLINK="${SW}/plink1.9/plink"
if [ ! -x "${PLINK}" ]; then
    PLINK=$(command -v plink || true)
    [ -n "${PLINK}" ] || { echo "ERROR: no plink binary found" >&2; exit 1; }
    echo "WARNING: falling back to ${PLINK} (snap builds are unreliable under WSL)" >&2
fi
echo "plink: ${PLINK}"

for f in "${PED_BASE}.ped" "${PED_BASE}.map" "${GENIC}" "${POPMAP}" "${GONE_SRC}/script_GONE.sh"; do
    [ -f "${f}" ] || { echo "ERROR: missing input ${f}" >&2; exit 1; }
done
if [ "${SET}" = "subpops" ]; then
    for POP in ${POPS}; do
        [ -s "${SAMPLES_DIR}/samples_${POP}.txt" ] || {
            echo "ERROR: missing ${SAMPLES_DIR}/samples_${POP}.txt -- run Rscript 00_shared_preProcessingAndAnalysis/01_data/scripts/deme_popmaps.R" >&2
            exit 1
        }
    done
fi

WORKBASE="${SCRATCH}/prep"
rm -rf "${WORKBASE}"; mkdir -p "${WORKBASE}"

# Stage the 133 MB .ped onto the VM's own disk once. plink scanning it across
# /mnt/d (9P) took the whole WSL VM down twice on 2026-10-01 with host commit
# charge near its ceiling; a single sequential cp is far gentler. Re-copied only
# when the size differs. The ORIGINAL .map still drives the SNP list below.
STAGE="/home/lican/ot_demog/mac1_R95_plink"
mkdir -p "${STAGE}"
for ext in ped map; do
    if [ "$(stat -c %s "${PED_BASE}.${ext}")" != "$(stat -c %s "${STAGE}/populations.plink.${ext}" 2>/dev/null || echo 0)" ]; then
        cp "${PED_BASE}.${ext}" "${STAGE}/populations.plink.${ext}"
    fi
done
PED_LOCAL="${STAGE}/populations.plink"

# ── 1. SNP list for the target chromosomes ───────────────────────────────────
# Filtering here (rather than with plink --chr) avoids plink's handling of
# non-numeric contig names entirely. The .map also carries a leading Stacks
# comment line, which this skips by construction.
awk -v chroms="${CHROMS}" 'BEGIN{n=split(chroms,a," "); for(i=1;i<=n;i++) keep[a[i]]=1}
     $1 in keep && $2 != "" {print $2}' "${PED_LOCAL}.map" > "${WORKBASE}/target_snps.txt"
echo "Target SNPs on ${CHROMS// /, }: $(wc -l < "${WORKBASE}/target_snps.txt")"

# ── 2. Per-population keep lists (FID IID) ───────────────────────────────────
# The .ped's FID is the CONTINENT (the Stacks run used popmap_continents.txt),
# so Italy cannot be selected on FID alone -- the country popmap supplies the
# sample ids and the .ped supplies each one's FID.
# CRLF guard: 00_shared_preProcessingAndAnalysis/01_data/popmaps/*.txt are Windows-authored, and "Italy\r" != "Italy".
awk '{print $1"\t"$2}' "${PED_LOCAL}.ped" | sed 's/\r$//' > "${WORKBASE}/fid_iid.txt"

for POP in ${POPS}; do
    if [ "${SET}" = "subpops" ]; then
        # one sample id per line, no header
        sed 's/\r$//' "${SAMPLES_DIR}/samples_${POP}.txt" | awk 'NF' > "${WORKBASE}/ids_${POP}.txt"
    else
        awk -F'\t' -v p="${POP}" '{gsub("\r","",$1); gsub("\r","",$2)} $2==p {print $1}' \
            "${POPMAP}" > "${WORKBASE}/ids_${POP}.txt"
    fi
    awk -v idf="${WORKBASE}/ids_${POP}.txt" '
        BEGIN{while((getline l < idf)>0){gsub("\r","",l); want[l]=1}}
        $2 in want {print $1" "$2}' "${WORKBASE}/fid_iid.txt" > "${WORKBASE}/keep_${POP}.txt"
    N=$(wc -l < "${WORKBASE}/keep_${POP}.txt")
    echo "${POP}: ${N} diploids"
    if [ "${N}" -lt 15 ]; then
        echo "  WARNING: GONE is unreliable below 15 diploids (${POP} has ${N})" >&2
    fi
    if [ "${N}" -eq 0 ]; then
        echo "ERROR: no samples matched for ${POP} -- check ${POPMAP} against the .ped ids" >&2
        exit 1
    fi
done

# ── 3. plink subset per population: samples, target chromosomes, drop genic ──
printf 'pop\tsnps_on_target_chroms\tsnps_after_genic_and_monomorphic_filter\n' > "${OUT}/gone_snp_counts.tsv"
for POP in ${POPS}; do
    # --maf 1e-8 drops SNPs that are MONOMORPHIC WITHIN THIS POPULATION. The SNP
    # set is ascertained globally (mac1_R95 over all 192 samples), so 40-56% of
    # it is invariant inside any one population: Italy 39.7%, Australia 43.6%,
    # USA 55.7%. Those markers carry no LD by construction, so including them
    # dilutes d-squared toward zero and biases Ne upward without bound. This is
    # the minimal defensible filter -- it removes only markers with literally
    # zero information. A real MAF threshold is deliberately NOT applied: it
    # would distort the LD spectrum that GONE integrates over.
    GENIC_ARGS=(--exclude range "${GENIC}")
    [ "${ALLSITES}" = "1" ] && GENIC_ARGS=()

    "${PLINK}" --file "${PED_LOCAL}" --memory 1000 \
          --keep "${WORKBASE}/keep_${POP}.txt" \
          --extract "${WORKBASE}/target_snps.txt" \
          "${GENIC_ARGS[@]}" \
          --maf 1e-8 \
          --allow-extra-chr --allow-no-sex --recode \
          --out "${WORKBASE}/${POP}" > "${WORKBASE}/${POP}.plink.log" 2>&1

    [ -f "${WORKBASE}/${POP}.map" ] || {
        echo "ERROR: plink produced no ${POP}.map -- see ${WORKBASE}/${POP}.plink.log" >&2
        exit 1
    }

    NB=$(wc -l < "${WORKBASE}/target_snps.txt")
    NA=$(wc -l < "${WORKBASE}/${POP}.map")
    printf '%s\t%s\t%s\n' "${POP}" "${NB}" "${NA}" >> "${OUT}/gone_snp_counts.tsv"
    echo "${POP}: ${NA} non-genic SNPs retained (of ${NB} on target chromosomes)"

    # GONE needs chromosome codes that are integers AND contiguous 1..N: its
    # driver loops `for n in 1..NCHR`, so a gap makes it silently analyse only
    # the prefix. Two traps here, both hit during setup:
    #   - plink has already renamed chr1->1, chr5->5, chr11->11 etc. on its own,
    #     so matching on the original "chrN" strings matches nothing.
    #   - what survives is 1,2,3,5,7,8,10,11 plus a non-numeric Schr6 -- numeric
    #     but full of holes.
    # Renumbering by order of first appearance is therefore done on whatever
    # plink actually emitted, not on the names we started from. Row count and
    # row order are untouched, so the .ped genotype columns stay aligned.
    awk 'NR==FNR { if (!($1 in seen)) seen[$1] = ++k; next }
         { $1 = seen[$1]; print $1"\t"$2"\t"$3"\t"$4 }' \
        "${WORKBASE}/${POP}.map" "${WORKBASE}/${POP}.map" > "${WORKBASE}/${POP}.map.int"
    mv "${WORKBASE}/${POP}.map.int" "${WORKBASE}/${POP}.map"
    echo "  ${POP}: chromosome codes -> $(cut -f1 "${WORKBASE}/${POP}.map" | sort -un | tr '\n' ' ')"

    # GONE's own example.ped uses a numeric FID and IND-style IIDs; our FID is
    # the continent string ("Europe"). Normalise to the documented shape rather
    # than trust the readers to cope, and set the sex column to 1 (plink writes
    # 0 = unknown, which GONE's example never exercises).
    awk '{ $1 = 1; $2 = "IND" NR; $5 = 1; print }' "${WORKBASE}/${POP}.ped" \
        > "${WORKBASE}/${POP}.ped.fmt"
    mv "${WORKBASE}/${POP}.ped.fmt" "${WORKBASE}/${POP}.ped"
done

# GONE_PREP_ONLY=1: stop after writing the per-population .ped/.map, so GONE
# itself can run elsewhere (CCAD: 04_demography/gone/scripts/ccad/gone_subpops.slurm). Local WSL went
# down three times on 2026-10-01 once GONE started, with host commit charge
# near its ceiling.
if [ "${GONE_PREP_ONLY:-0}" = "1" ]; then
    echo "PREP_ONLY: inputs in ${WORKBASE}/<POP>.{ped,map}; GONE not run"
    exit 0
fi

# ── 4. GONE runs ─────────────────────────────────────────────────────────────
run_gone() {
    local POP="$1" CMMB="$2"
    local TAG="${POP}_cM${CMMB}"
    local WORK="${SCRATCH}/${TAG}"

    # A fresh copy of the whole GONE tree per run: script_GONE.sh writes its
    # TEMPORARY_FILES and outputs into its own directory, so two concurrent or
    # successive runs sharing a tree clobber each other.
    rm -rf "${WORK}"; mkdir -p "${WORK}"
    cp -r "${GONE_SRC}/." "${WORK}/"
    cp "${WORKBASE}/${POP}.ped" "${WORK}/${TAG}.ped"
    cp "${WORKBASE}/${POP}.map" "${WORK}/${TAG}.map"

    # The GONE tree lives on /mnt/d and is Windows-authored -> CRLF would make
    # bash read "PHASE=2\r" and the numeric comparisons inside GONE fail.
    sed -i 's/\r$//' "${WORK}/script_GONE.sh" "${WORK}/INPUT_PARAMETERS_FILE" "${WORK}/PROGRAMMES/"*.sh
    chmod +x "${WORK}/script_GONE.sh" "${WORK}/PROGRAMMES/"* 2>/dev/null || true

    # script_GONE.sh calls stage 2 without $threads, so GONEparallel.sh grabs
    # every online core whatever INPUT_PARAMETERS_FILE says (gone skill SS3).
    # Harmless in serial, wrong the moment runs are packed; patch it anyway.
    sed -i 's|GONEparallel.sh -hc \$hc outfileLD \$REPS$|GONEparallel.sh -hc $hc outfileLD $REPS $threads|' \
        "${WORK}/script_GONE.sh"
    grep -q 'GONEparallel.sh -hc \$hc outfileLD \$REPS \$threads' "${WORK}/script_GONE.sh" || {
        echo "  [${TAG}] ERROR: GONEparallel threads patch did not apply" >&2
        return 1
    }

    sed -i -E "s/^cMMb=[^ ]*/cMMb=${CMMB}/"  "${WORK}/INPUT_PARAMETERS_FILE"
    sed -i -E "s/^PHASE=[^ ]*/PHASE=2/"      "${WORK}/INPUT_PARAMETERS_FILE"
    sed -i -E "s/^maxNCHROM=[^ ]*/maxNCHROM=-99/" "${WORK}/INPUT_PARAMETERS_FILE"
    if [ "${QUICK}" = "1" ]; then
        sed -i -E "s/^REPS=[^ ]*/REPS=5/" "${WORK}/INPUT_PARAMETERS_FILE"
    fi

    echo "  [${TAG}] running GONE (cMMb=${CMMB})..."
    ( cd "${WORK}" && bash script_GONE.sh "${TAG}" ) > "${OUT}/${TAG}.run.log" 2>&1 || {
        echo "  [${TAG}] FAILED -- see ${OUT}/${TAG}.run.log" >&2
        return 1
    }

    local NE="${WORK}/Output_Ne_${TAG}"
    if [ -f "${NE}" ]; then
        cp "${NE}" "${OUT}/Output_Ne_${TAG}"
        [ -f "${WORK}/Output_d2_${TAG}" ] && cp "${WORK}/Output_d2_${TAG}" "${OUT}/" || true
        [ -f "${WORK}/OUTPUT_${TAG}" ] && cp "${WORK}/OUTPUT_${TAG}" "${OUT}/" || true
        # cMMb is only used when .map column 3 sums to zero; the per-chromosome
        # "cM per Mb" line in OUTPUT_ is the only proof it was (gone skill SS1).
        local NCHR NCM
        NCHR=$(tail -n 1 "${WORKBASE}/${POP}.map" | cut -f1)
        NCM=$(grep -c "cM per Mb" "${WORK}/OUTPUT_${TAG}" 2>/dev/null || true)
        if [ "${NCM:-0}" != "${NCHR}" ]; then
            echo "  [${TAG}] FAILED: cMMb used on ${NCM:-0}/${NCHR} chromosomes" >&2
            return 1
        fi
        echo "  [${TAG}] OK -> ${OUT}/Output_Ne_${TAG} (cMMb on ${NCM}/${NCHR} chromosomes)"
    else
        echo "  [${TAG}] FAILED: no Output_Ne_${TAG} produced" >&2
        return 1
    fi
}

# Full grid: every population at every cM/Mb (3 x 3 = 9 runs). The primary
# value goes first for all populations, so a failure late in the bracket still
# leaves a complete primary-value result set behind.
FAIL=0
for POP in ${POPS}; do
    run_gone "${POP}" "${CMMB_PRIMARY}" || FAIL=1
done
for CMMB in ${CMMB_SENS}; do
    for POP in ${POPS}; do
        run_gone "${POP}" "${CMMB}" || FAIL=1
    done
done

if [ "${FAIL}" -eq 0 ]; then
    echo "gone.sh completed successfully"
else
    echo "gone.sh finished WITH FAILURES" >&2
fi
exit "${FAIL}"
