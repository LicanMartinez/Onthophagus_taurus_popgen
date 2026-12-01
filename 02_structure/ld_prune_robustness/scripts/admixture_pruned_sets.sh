#!/usr/bin/env bash
# admixture_pruned_sets.sh  LD-pruned (r^2 <= 0.2) ADMIXTURE K=1..9 (--cv) for the maf1, mac2 and mac1 sets (WSL)
# -----------------------------------------------------------------------------
# admixture_pruned.sh pruned only the maf5 single-SNP set. The ADMIXTURE canonical of the
# resubmission (v2.6) is chosen among pruned versions of every set, so this prunes the plink
# filesets of 02_structure/admixture (all SNPs, unpruned) with the same window
# (--indep-pairwise 50 5 0.2) and runs ADMIXTURE on each, one set after the other.
#
# Inputs:  02_structure/admixture/files/<set>_R95_all192/admixture.{ped,map}
# Outputs: 02_structure/ld_prune_robustness/files/admixture/<set>_r02/
#              admixture_pruned.{K}.Q , log{K}.out , cv_error.csv , admixture_pruned.{map,nosex} , prune.log
# Run (from Windows): wsl bash /mnt/d/.../Onthophagus/02_structure/ld_prune_robustness/scripts/admixture_pruned_sets.sh
set -euo pipefail

ROOT="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
SW="/mnt/d/Lican/uni/Doctorado/Workspace/Bombus_popgen/0_SharedAnalysis/assets/software"
PLINK="${SW}/plink1.9/plink"          # the snap plink is broken under WSL
OUTROOT="${ROOT}/02_structure/ld_prune_robustness/files/admixture"
SCRATCH="/home/lican/ot_admix_pruned_sets"
SETS="${OT_ADMIX_SETS:-maf1 mac2}"   # mac1 dropped (Lican 2026-10-23)

command -v admixture32 >/dev/null 2>&1 || { echo "ERROR: admixture32 not on PATH" >&2; exit 1; }
[ -x "${PLINK}" ] || { echo "ERROR: plink not found at ${PLINK}" >&2; exit 1; }

run_set() {
  local SET="$1"
  local IN="${ROOT}/02_structure/admixture/files/${SET}_R95_all192/admixture"
  local WORK="${SCRATCH}/${SET}_r02" OUT="${OUTROOT}/${SET}_r02"
  mkdir -p "${WORK}" "${OUT}"
  cp "${IN}.ped" "${IN}.map" "${WORK}/"
  cd "${WORK}"
  "${PLINK}" --file admixture --allow-extra-chr --allow-no-sex \
      --indep-pairwise 50 5 0.2 --out pruned > "${OUT}/prune.log" 2>&1
  "${PLINK}" --file admixture --allow-extra-chr --allow-no-sex \
      --extract pruned.prune.in --recode12 --out admixture_pruned >> "${OUT}/prune.log" 2>&1
  echo "${SET}_r02: $(wc -l < admixture_pruned.map) SNPs kept of $(wc -l < admixture.map)"
  for K in 1 2 3 4 5 6 7 8 9; do
    [ -f "${OUT}/log${K}.out" ] && continue
    admixture32 --cv admixture_pruned.ped "${K}" -j4 > "log${K}.out" 2>&1
    cp "log${K}.out" admixture_pruned."${K}".Q "${OUT}/"
  done
  printf 'k,cv_error\n' > "${OUT}/cv_error.csv"
  for K in 1 2 3 4 5 6 7 8 9; do
    CV=$(grep -h "^CV error" "${OUT}/log${K}.out" | awk '{print $NF}' | head -1)
    printf '%s,%s\n' "${K}" "${CV:-NA}" >> "${OUT}/cv_error.csv"
  done
  cp admixture_pruned.map admixture_pruned.nosex "${OUT}/" 2>/dev/null || cp admixture_pruned.map "${OUT}/"
  echo "${SET}_r02 done"
}

for S in ${SETS}; do run_set "${S}"; done   # serial: three parallel sets ran WSL (4 cores, 3 GB) out of resources
echo "admixture_pruned_sets.sh completed successfully"
