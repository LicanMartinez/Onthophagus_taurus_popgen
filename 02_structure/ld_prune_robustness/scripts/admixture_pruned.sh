#!/usr/bin/env bash
# admixture_pruned.sh  ADMIXTURE K=1..9 (--cv) on the three LD-pruned sets (WSL)
# -----------------------------------------------------------------------------
# Revision item G1.1 (Molecular Ecology, Reviewer 1): the published ADMIXTURE run
# used SNPs in linkage. This re-runs it on the single-SNP-per-RAD-locus dataset
# pruned at r^2 = 0.1 / 0.2 / 0.5, so the CV-optimal K can be compared against the
# published one across the whole grid instead of a single arbitrary threshold.
#
# populations_singleSNP.sh materialised a plink fileset only for r^2=0.2
# (admixture_pruned.{ped,map}). This script materialises r^2=0.1 and 0.5 with the
# same --extract/--recode12 pattern and then runs all three.
#
# Companion R module: 02_structure/ld_prune_robustness/scripts/ld_prune_robustness.R (imports the CV table).
#
# Inputs:  00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/populations.plink.{ped,map}
#          00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/pruned_r{01,02,05}.prune.in
# Outputs: 02_structure/ld_prune_robustness/files/admixture/r{01,02,05}/
#              admixture_pruned.{K}.Q , log{K}.out , cv_error.csv
set -euo pipefail

ROOT="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
SW="/mnt/d/Lican/uni/Doctorado/Workspace/Bombus_popgen/0_SharedAnalysis/assets/software"
# NOTE: the snap-installed plink is broken under WSL; always use this build.
PLINK="${SW}/plink1.9/plink"

PDIR="${ROOT}/00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP"
OUTROOT="${ROOT}/02_structure/ld_prune_robustness/files/admixture"
# ADMIXTURE writes its .Q/.P next to the CWD, so each set runs in its own dir.
SCRATCH="/home/lican/ot_admix_pruned"

# admixture32 (not `admixture`) -- the 64-bit build in /usr/local/bin segfaults
# under WSL2 on this dataset; the 32-bit one runs fine. admixture.sh used the
# same binary for the published run, so the comparison stays like-for-like.
command -v admixture32 >/dev/null 2>&1 || { echo "ERROR: admixture32 not on PATH" >&2; exit 1; }
[ -x "${PLINK}" ] || { echo "ERROR: plink not found at ${PLINK}" >&2; exit 1; }

mkdir -p "${OUTROOT}" "${SCRATCH}"

for TAG in r01 r02 r05; do
  WORK="${SCRATCH}/${TAG}"
  OUT="${OUTROOT}/${TAG}"
  mkdir -p "${WORK}" "${OUT}"

  # ── 1. Materialise the pruned plink fileset ────────────────────────────────
  # r02 already exists from populations_singleSNP.sh; rebuilt here anyway so
  # all three are produced by identical commands (no provenance asymmetry).
  "${PLINK}" --file "${PDIR}/populations.plink" \
      --allow-extra-chr --allow-no-sex \
      --extract "${PDIR}/pruned_${TAG}.prune.in" \
      --recode12 --out "${WORK}/admixture_pruned" \
      > "${OUT}/plink_recode.log" 2>&1

  NSNP=$(wc -l < "${WORK}/admixture_pruned.map")
  echo "${TAG}: ${NSNP} SNPs in the recoded fileset"

  # ── 2. ADMIXTURE K = 1..9 with cross-validation ────────────────────────────
  cd "${WORK}"
  for K in 1 2 3 4 5 6 7 8 9; do
    if [ -f "${OUT}/log${K}.out" ]; then
      echo "  ${TAG} K=${K}: already done, skipping"
      continue
    fi
    echo "  ${TAG} K=${K} ..."
    admixture32 --cv admixture_pruned.ped "${K}" -j6 > "log${K}.out" 2>&1
    cp "log${K}.out" "${OUT}/"
    cp admixture_pruned."${K}".Q "${OUT}/" 2>/dev/null || true
  done

  # ── 3. Collect the CV errors ───────────────────────────────────────────────
  # ADMIXTURE prints e.g. "CV error (K=3): 0.44827"
  printf 'k,cv_error\n' > "${OUT}/cv_error.csv"
  for K in 1 2 3 4 5 6 7 8 9; do
    CV=$(grep -h "^CV error" "${OUT}/log${K}.out" | awk '{print $NF}' | head -1)
    printf '%s,%s\n' "${K}" "${CV:-NA}" >> "${OUT}/cv_error.csv"
  done
  cp admixture_pruned.map "${OUT}/admixture_pruned.map"
  cp admixture_pruned.nosex "${OUT}/admixture_pruned.nosex" 2>/dev/null || true
  cat "${OUT}/cv_error.csv"
done

echo "admixture_pruned.sh completed successfully"
