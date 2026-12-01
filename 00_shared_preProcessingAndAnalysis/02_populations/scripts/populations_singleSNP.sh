#!/usr/bin/env bash
# populations_singleSNP.sh  One SNP per RAD locus + an LD-pruning grid (WSL)
# -----------------------------------------------------------------------------
# Revision item G1.1 (Molecular Ecology): Reviewer 1 objected that the PCA and
# ADMIXTURE analyses were run on SNPs in linkage -- multiple SNPs per RAD locus,
# no LD pruning. This rebuilds the NEUTRAL dataset with `--write-single-snp`
# from the existing 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks catalog and then prunes it at three r^2 thresholds.
#
# SCOPE: neutral/structure analyses ONLY (PCA, ADMIXTURE). The selection scans
# (PBS, CLR) deliberately keep the full maf01 / mac1 sets -- thinning to one SNP
# per locus and pruning on LD would erase the very sweep signal they measure.
#
# THE r^2 GRID IS THE POINT. Rather than fixing 0.2 a priori, all three are built
# so the threshold can be chosen after seeing how many SNPs each retains and
# whether the five-group structure survives. Only files are produced here; no
# choice is made.
#
# NOT re-run: fineRADstructure/RADpainter. It works on one HAPLOTYPE per RAD
# locus, so it is already free of intra-locus linkage -- and --write-single-snp
# implies --no-haps, so a single-SNP set cannot feed it at all. That is a
# Methods sentence, not a computation.
#
# Inputs:  00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/{catalog.calls,catalog.fa.gz}
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_continents.txt
# Outputs: 00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/...
#          00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/pruned_r{01,02,05}.{prune.in,...}
#          results/overnight/single_snp_counts.tsv
set -euo pipefail

ROOT="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
SW="/mnt/d/Lican/uni/Doctorado/Workspace/Bombus_popgen/0_SharedAnalysis/assets/software"
PLINK="${SW}/plink1.9/plink"
SCRATCH="/home/lican/ot_singlesnp"

OUTDIR="${ROOT}/00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP"
POPMAP="${ROOT}/00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_continents.txt"
COUNTS="${ROOT}/project_tools/out/overnight/single_snp_counts.tsv"

cd "${ROOT}"

command -v populations >/dev/null 2>&1 || { echo "ERROR: Stacks populations not on PATH" >&2; exit 1; }
[ -x "${PLINK}" ] || { echo "ERROR: plink not found at ${PLINK}" >&2; exit 1; }
[ -f "00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/catalog.calls" ] || { echo "ERROR: 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks catalog missing" >&2; exit 1; }

mkdir -p "${OUTDIR}" "${SCRATCH}"

# ── 1. Stage the catalog on the native fs ────────────────────────────────────
# 2.4 GB read through the /mnt/d 9P bridge is the slow part of this job; the
# native copy pays for itself. It is removed at the end -- C: has ~14 GB free.
if [ ! -f "${SCRATCH}/gstacks/catalog.calls" ]; then
    echo "Staging 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks catalog to ${SCRATCH} (2.4 GB, one-time)..."
    mkdir -p "${SCRATCH}/gstacks"
    cp 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/catalog.calls 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/catalog.fa.gz 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/catalog.chrs.tsv "${SCRATCH}/gstacks/"
fi

# ── 2. populations with --write-single-snp ───────────────────────────────────
# Identical to the neutral run in 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations.sh apart from that one
# flag, so the comparison against the published set is clean.
# --write-single-snp (first SNP per locus) rather than --write-random-snp: it is
# deterministic and so reproducible from the catalog alone.
if [ ! -f "${SCRATCH}/out/populations.snps.vcf" ]; then
    mkdir -p "${SCRATCH}/out"
    echo "Running populations --write-single-snp ..."
    populations -P "${SCRATCH}/gstacks/" -O "${SCRATCH}/out" \
        -M "${POPMAP}" \
        --write-single-snp --min-maf 0.05 -R 0.95 -t 6 --vcf --plink
fi

cp "${SCRATCH}/out/"populations.* "${OUTDIR}/" 2>/dev/null || true
echo "Stacks output copied to ${OUTDIR}"

# ── 3. LD-pruning grid ───────────────────────────────────────────────────────
printf 'dataset\tsnps\n' > "${COUNTS}"
N_SINGLE=$(grep -vc '^#' "${OUTDIR}/populations.snps.vcf" || echo 0)
printf 'single_snp_maf05\t%s\n' "${N_SINGLE}" >> "${COUNTS}"
echo "single-SNP set: ${N_SINGLE} SNPs"

for R2 in 0.1 0.2 0.5; do
    TAG="r${R2/./}"
    "${PLINK}" --file "${OUTDIR}/populations.plink" \
        --allow-extra-chr --allow-no-sex \
        --indep-pairwise 50 5 "${R2}" \
        --out "${OUTDIR}/pruned_${TAG}" > "${OUTDIR}/pruned_${TAG}.plink.log" 2>&1 || {
            echo "WARNING: pruning at r2=${R2} failed -- see ${OUTDIR}/pruned_${TAG}.plink.log" >&2
            continue
        }
    N=$(wc -l < "${OUTDIR}/pruned_${TAG}.prune.in" 2>/dev/null || echo 0)
    printf 'pruned_%s\t%s\n' "${TAG}" "${N}" >> "${COUNTS}"
    echo "  r2=${R2}: ${N} SNPs retained"

    # Materialise the r2=0.2 set (the conventional default) as a usable plink
    # fileset so ADMIXTURE can be pointed at it tomorrow without re-pruning.
    if [ "${R2}" = "0.2" ]; then
        "${PLINK}" --file "${OUTDIR}/populations.plink" \
            --allow-extra-chr --allow-no-sex \
            --extract "${OUTDIR}/pruned_${TAG}.prune.in" \
            --recode12 --out "${OUTDIR}/admixture_pruned" \
            > "${OUTDIR}/admixture_pruned.plink.log" 2>&1 || true
    fi
done

# ── 4. Reclaim the staged catalog ────────────────────────────────────────────
rm -rf "${SCRATCH}/gstacks"
echo "Staged catalog removed; kept ${SCRATCH}/out"

cat "${COUNTS}"
echo "populations_singleSNP.sh completed successfully"
