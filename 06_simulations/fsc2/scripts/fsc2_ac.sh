#!/usr/bin/env bash
# fsc2_ac.sh  Per-site allele counts for every fastsimcoal2 arena deme  [WSL]
# Revision item G2.4 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# WHAT THIS DOES
#   One bcftools pass per deme over the mac1_R95 VCF, producing the same
#   CHROM/POS/AC/AN table that module 16 already produced for Italy, Australia
#   and USA. fsc2_sfs.py turns those tables into the observed joint SFS.
#
#   Module 16 made the three country-level tables as a by-product of the CLR
#   scan; the fsc2 arenas need eight more (Spain, France, and the six
#   sub-populations). Those three are REUSED, not recomputed -- the whole-VCF
#   pass is the single most expensive step here and the definition is identical.
#
# WHY THE VCF IS COPIED INTO WSL FIRST
#   Reading it repeatedly across /mnt/d is a severe I/O bottleneck on this
#   machine. Same staging pattern (and same staging directory) as
#   sweepfinder.sh, deliberately: if that module's staged VCF is still there,
#   this script pays nothing.
#
# Run from the repo root inside WSL:  bash 06_simulations/fsc2/scripts/fsc2_ac.sh
#
# Inputs:  00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.snps.vcf
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/demes/samples_<GROUP>.txt   (deme_popmaps.R)
# Outputs: 06_simulations/fsc2/files/ac/<GROUP>/all_sites_ac.tsv
#          06_simulations/fsc2/files/ac/ac_manifest.tsv

set -euo pipefail

VCF=00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.snps.vcf
PM=00_shared_preProcessingAndAnalysis/01_data/popmaps/demes
OUT=06_simulations/fsc2/files/ac
STAGE=/home/lican/ot_sweepfinder      # shared with sweepfinder.sh on purpose
STAGE_VCF="${STAGE}/populations.snps.vcf"
M16=00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts   # from allele_counts.sh

# Groups module 16 already computed, with the identical country-level sample set.
REUSE="Italy Australia USA"
NEW="Spain France Australia_West Australia_East Australia_Canberra \
     USA_Florida USA_east USA_midWest"

command -v bcftools >/dev/null || { echo "ERROR: bcftools not on PATH" >&2; exit 1; }
[ -d "${PM}" ] || { echo "ERROR: missing ${PM}. Run: Rscript 00_shared_preProcessingAndAnalysis/01_data/scripts/deme_popmaps.R" >&2; exit 1; }

mkdir -p "${OUT}" "${STAGE}"

# ── 0. Stage + index the VCF (skipped when sweepfinder.sh already did it) ──
if [ ! -f "${STAGE_VCF}" ]; then
    echo "Staging VCF to native WSL filesystem (one-time; slow /mnt/d read)..."
    cp "${VCF}" "${STAGE_VCF}"
fi
if [ ! -f "${STAGE_VCF}.gz" ]; then
    # Stacks output is not coordinate-sorted.
    mkdir -p "${STAGE}/sort_tmp"
    bcftools sort -T "${STAGE}/sort_tmp" -Oz -o "${STAGE_VCF}.gz" "${STAGE_VCF}"
    rm -rf "${STAGE}/sort_tmp"
fi

# ── 1. Reuse the three tables module 16 already produced ─────────────────────
for POP in ${REUSE}; do
    SRC="${M16}/${POP}/all_sites_ac.tsv"
    DST="${OUT}/${POP}/all_sites_ac.tsv"
    mkdir -p "${OUT}/${POP}"
    if [ -f "${DST}" ]; then
        echo "  ${POP}: already present, skipped"
    elif [ -f "${SRC}" ]; then
        cp "${SRC}" "${DST}"
        echo "  ${POP}: reused from module 16"
    else
        echo "ERROR: ${SRC} missing -- rerun sweepfinder.sh or add ${POP} to NEW" >&2
        exit 1
    fi
done

# ── 2. One pass per new deme ─────────────────────────────────────────────────
# --force-samples: the 00_shared_preProcessingAndAnalysis/01_data/popmaps come from the sample metadata, the VCF from
# Stacks; without it a single ID present in one and not the other aborts the
# whole run instead of reporting the gap. The count check below is what
# actually catches a mismatch, loudly.
for POP in ${NEW}; do
    SAMP="${PM}/samples_${POP}.txt"
    [ -f "${SAMP}" ] || { echo "ERROR: missing ${SAMP}" >&2; exit 1; }
    DST="${OUT}/${POP}/all_sites_ac.tsv"
    mkdir -p "${OUT}/${POP}"
    if [ -f "${DST}" ]; then
        echo "  ${POP}: already present, skipped"
        continue
    fi
    WANT=$(wc -l < "${SAMP}")
    GOT=$(bcftools query -l "${STAGE_VCF}.gz" | grep -cxFf "${SAMP}" || true)
    echo "  ${POP}: ${GOT}/${WANT} samples found in the VCF"
    [ "${GOT}" -eq "${WANT}" ] || {
        echo "ERROR: ${POP} lost $((WANT-GOT)) sample(s) between the metadata and the VCF." >&2
        echo "       Fix the popmap rather than proceeding: a deme with the wrong" >&2
        echo "       sample set produces a plausible-looking, wrong SFS." >&2
        exit 1; }
    bcftools view -S "${SAMP}" --force-samples -Ou "${STAGE_VCF}.gz" | \
        bcftools +fill-tags -Ou -- -t AC,AN | \
        bcftools query -f '%CHROM\t%POS\t%INFO/AC\t%INFO/AN\n' > "${DST}"
done

# ── 3. Manifest, and the invariant that matters ──────────────────────────────
# Every table is one pass over the SAME VCF, so all of them must have exactly
# the same number of rows (sites), whatever the sample set. A short table means
# the pass was truncated -- the joint projection downstream would silently drop
# to the intersection and nobody would notice.
printf 'group\tn_samples\tn_sites\tmax_an\n' > "${OUT}/ac_manifest.tsv"
NREF=""
for POP in ${REUSE} ${NEW}; do
    F="${OUT}/${POP}/all_sites_ac.tsv"
    N=$(wc -l < "${F}")
    NS=$(wc -l < "${PM}/samples_${POP}.txt")
    MAXAN=$(cut -f4 "${F}" | sort -n | tail -1)
    printf '%s\t%s\t%s\t%s\n' "${POP}" "${NS}" "${N}" "${MAXAN}" >> "${OUT}/ac_manifest.tsv"
    if [ -z "${NREF}" ]; then NREF="${N}"; fi
    [ "${N}" -eq "${NREF}" ] || {
        echo "ERROR: ${POP} has ${N} sites, expected ${NREF} (same VCF)." >&2
        echo "       Delete ${F} and rerun." >&2
        exit 1; }
done
column -t "${OUT}/ac_manifest.tsv"
echo "fsc2_ac.sh completed successfully"
