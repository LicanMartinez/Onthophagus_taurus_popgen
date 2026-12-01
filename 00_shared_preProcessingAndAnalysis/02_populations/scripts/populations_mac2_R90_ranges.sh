#!/usr/bin/env bash
# populations_mac2_R90_ranges.sh  Per-range Stacks run for within-range structure (WSL)
# -----------------------------------------------------------------------------
# One populations run per invaded range on its own samples only (the whole range as one population, so
# -R is the range-wide call rate): --min-mac 2 -R 0.90 --write-single-snp. Canonical set for the
# within-range ADMIXTURE (02_structure/admixture_intracont, OT_AI_SET=mac2R90) and for the mac2R90
# variant of the within-range PCAs (intracont_{australia,usa}.R with OT_IC_SET=mac2R90).
#
# Run:     bash 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations_mac2_R90_ranges.sh   (WSL, repo root)
# Inputs:  00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/{catalog.calls,catalog.fa.gz,catalog.chrs.tsv}
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_{Australia,usa}.txt
# Outputs: 00_shared_preProcessingAndAnalysis/02_populations/populations_mac2_R90_single_{aus38,usa103}/
#              populations.snps.vcf, populations.plink.{ped,map}, populations.log, populations.sumstats_summary.tsv
set -euo pipefail

ROOT="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
GST="${ROOT}/00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks"
POPMAPS="${ROOT}/00_shared_preProcessingAndAnalysis/01_data/popmaps"
OUTROOT="${ROOT}/00_shared_preProcessingAndAnalysis/02_populations"
# /mnt/d is ~20x slower: the catalog is staged once on the WSL disk (shared with admixture_intracont.sh)
SCRATCH="/home/lican/ot_admix_intracont"

command -v populations >/dev/null 2>&1 || { echo "ERROR: Stacks populations not on PATH" >&2; exit 1; }
if [ ! -f "${SCRATCH}/gstacks/catalog.calls" ]; then
  mkdir -p "${SCRATCH}/gstacks"
  cp "${GST}/catalog.calls" "${GST}/catalog.fa.gz" "${GST}/catalog.chrs.tsv" "${SCRATCH}/gstacks/"
fi

for RS in aus38:popmap_Australia.txt usa103:popmap_usa.txt; do
  IFS=: read -r TAG PMAP <<< "${RS}"
  WORK="${SCRATCH}/ranges/${TAG}"; OUT="${OUTROOT}/populations_mac2_R90_single_${TAG}"
  mkdir -p "${WORK}" "${OUT}"
  awk 'BEGIN{OFS="\t"} {print $1, "range"}' "${POPMAPS}/${PMAP}" > "${WORK}/popmap.txt"
  populations -P "${SCRATCH}/gstacks/" -O "${WORK}" -M "${WORK}/popmap.txt" \
      --min-mac 2 -R 0.90 --write-single-snp -t 6 --vcf --plink > "${WORK}/stdout.log" 2>&1
  cp "${WORK}"/populations.{snps.vcf,plink.ped,plink.map,log,sumstats_summary.tsv} "${OUT}/"
  echo "${TAG}: $(grep -vc '^#' "${OUT}/populations.snps.vcf") SNPs"
done
echo "populations_mac2_R90_ranges.sh completed successfully"
