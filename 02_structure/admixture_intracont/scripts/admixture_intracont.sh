#!/usr/bin/env bash
# admixture_intracont.sh  ADMIXTURE K=1..4 (--cv, 10 seeds) within Australia and within North America (WSL)
# -----------------------------------------------------------------------------
# Formal test of the number of clusters behind the intra-continental PCAs
# (02_structure/intracont_{australia,usa}). Two SNP sets (OT_AI_SET):
#   mac2R90  (default, canonical) Stacks populations re-run from the gstacks catalog on the range
#            samples only: --min-mac 2 -R 0.90 --write-single-snp; then r^2 0.2 pruning within range.
#   pcaset   the dataset of the intra-continental PCA (populations_mac1_R95_{aus38,usa103}, all SNPs per
#            locus), r^2 0.2 pruning within range. One dataset for PCA and ADMIXTURE.
#   maf5sub  range subset of the global maf5 single-SNP set (populations_maf5_R95_all192_singleSNP),
#            maf 5 % re-applied within range, r^2 0.2 pruning within range. Loses the range-private
#            variation the global maf filter removed; kept for comparison.
#
# Run:     OT_AI_SET=mac2R90 bash 02_structure/admixture_intracont/scripts/admixture_intracont.sh   (WSL, repo root)
# Inputs:  00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/{catalog.calls,catalog.fa.gz,catalog.chrs.tsv}
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_{Australia,usa}.txt
#          00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/populations.plink.{ped,map}  (maf5sub)
# Outputs: 02_structure/admixture_intracont/files/<set>/{aus38,usa103}/
#              admixture.{K}.s{rep}.Q , log{K}.s{rep}.out , admixture.nosex , cv_error.csv (k,rep,cv,loglik)
# Companion R module: 02_structure/admixture_intracont/scripts/admixture_intracont.R
set -euo pipefail

SET="${OT_AI_SET:-mac2R90}"
ROOT="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
SW="/mnt/d/Lican/uni/Doctorado/Workspace/Bombus_popgen/0_SharedAnalysis/assets/software"
# NOTE: the snap-installed plink is broken under WSL; always use this build.
PLINK="${SW}/plink1.9/plink"

GST="${ROOT}/00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks"
POPMAPS="${ROOT}/00_shared_preProcessingAndAnalysis/01_data/popmaps"
PDIR="${ROOT}/00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP"
OUTROOT="${ROOT}/02_structure/admixture_intracont/files/${SET}"
SCRATCH="/home/lican/ot_admix_intracont"
KMAX=4
NREP=10

command -v admixture32 >/dev/null 2>&1 || { echo "ERROR: admixture32 not on PATH" >&2; exit 1; }
[ -x "${PLINK}" ] || { echo "ERROR: plink not found at ${PLINK}" >&2; exit 1; }

if [ "${SET}" = "mac2R90" ]; then
  command -v populations >/dev/null 2>&1 || { echo "ERROR: Stacks populations not on PATH" >&2; exit 1; }
  # /mnt/d is ~20x slower: stage the catalog on the WSL disk once
  if [ ! -f "${SCRATCH}/gstacks/catalog.calls" ]; then
    echo "Staging gstacks catalog to ${SCRATCH}/gstacks (2.4 GB, one-time)..."
    mkdir -p "${SCRATCH}/gstacks"
    cp "${GST}/catalog.calls" "${GST}/catalog.fa.gz" "${GST}/catalog.chrs.tsv" "${SCRATCH}/gstacks/"
  fi
fi

for RS in aus38:Australia:popmap_Australia.txt usa103:USA:popmap_usa.txt; do
  IFS=: read -r TAG FID PMAP <<< "${RS}"
  WORK="${SCRATCH}/${SET}/${TAG}"; OUT="${OUTROOT}/${TAG}"
  mkdir -p "${WORK}" "${OUT}"

  # ── 1. SNP set of the range → prune r^2 0.2 within range ───────────────────
  if [ "${SET}" = "mac2R90" ]; then
    # one population (the whole range) so -R 0.90 is the range-wide call rate
    awk 'BEGIN{OFS="\t"} {print $1, "range"}' "${POPMAPS}/${PMAP}" > "${WORK}/popmap.txt"
    if [ ! -f "${WORK}/pop/populations.plink.ped" ]; then
      mkdir -p "${WORK}/pop"
      populations -P "${SCRATCH}/gstacks/" -O "${WORK}/pop" -M "${WORK}/popmap.txt" \
          --min-mac 2 -R 0.90 --write-single-snp -t 6 --plink > "${OUT}/populations.stdout" 2>&1
    fi
    cp "${WORK}/pop/populations.log" "${OUT}/"
    "${PLINK}" --file "${WORK}/pop/populations.plink" --allow-extra-chr --allow-no-sex \
        --make-bed --out "${WORK}/sub" > "${OUT}/plink_subset.log" 2>&1
  elif [ "${SET}" = "pcaset" ]; then
    # the very dataset of the intra-continental PCA; LD pruning below removes same-locus SNPs
    "${PLINK}" --file "${ROOT}/00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_${TAG}/populations.plink" \
        --allow-extra-chr --allow-no-sex --make-bed --out "${WORK}/sub" > "${OUT}/plink_subset.log" 2>&1
  else
    awk -v f="${FID}" '$1 == f {print $1, $2}' "${PDIR}/populations.plink.ped" > "${WORK}/keep.txt"
    "${PLINK}" --file "${PDIR}/populations.plink" --allow-extra-chr --allow-no-sex \
        --keep "${WORK}/keep.txt" --maf 0.05 --make-bed --out "${WORK}/sub" > "${OUT}/plink_subset.log" 2>&1
  fi
  echo "${TAG}: $(wc -l < "${WORK}/sub.fam") samples, $(wc -l < "${WORK}/sub.bim") SNPs before pruning"
  "${PLINK}" --bfile "${WORK}/sub" --allow-extra-chr --allow-no-sex \
      --indep-pairwise 50 10 0.2 --out "${WORK}/prune" > "${OUT}/plink_prune.log" 2>&1
  "${PLINK}" --bfile "${WORK}/sub" --allow-extra-chr --allow-no-sex \
      --extract "${WORK}/prune.prune.in" --recode12 --out "${WORK}/admixture" > "${OUT}/plink_recode.log" 2>&1
  echo "${TAG}: $(wc -l < "${WORK}/admixture.map") SNPs after r2 0.2 pruning"
  cp "${WORK}/admixture.map" "${WORK}/admixture.nosex" "${OUT}/" 2>/dev/null || true

  # ── 2. ADMIXTURE K = 1..KMAX × NREP seeds, 5-fold CV ────────────────────────
  cd "${WORK}"
  for K in $(seq 1 ${KMAX}); do
    for R in $(seq 1 ${NREP}); do
      if [ -f "${OUT}/log${K}.s${R}.out" ]; then continue; fi
      admixture32 --cv -s "${R}" admixture.ped "${K}" -j6 > "log${K}.s${R}.out" 2>&1
      cp "log${K}.s${R}.out" "${OUT}/"
      cp "admixture.${K}.Q" "${OUT}/admixture.${K}.s${R}.Q"
    done
    echo "  ${TAG} K=${K} done"
  done

  # ── 3. Collect CV error and log-likelihood ──────────────────────────────────
  printf 'k,rep,cv,loglik\n' > "${OUT}/cv_error.csv"
  for K in $(seq 1 ${KMAX}); do
    for R in $(seq 1 ${NREP}); do
      CV=$(grep -h "^CV error" "${OUT}/log${K}.s${R}.out" | awk '{print $NF}' | head -1)
      LL=$(grep -h "^Loglikelihood:" "${OUT}/log${K}.s${R}.out" | awk '{print $2}' | tail -1)
      printf '%s,%s,%s,%s\n' "${K}" "${R}" "${CV:-NA}" "${LL:-NA}" >> "${OUT}/cv_error.csv"
    done
  done
  cd "${ROOT}"
done

echo "admixture_intracont.sh (${SET}) completed successfully"
