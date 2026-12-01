#!/usr/bin/env bash
# baypass_local.sh  Run STEP=full and STEP=pod on WSL with the files staged on the
# native WSL disk (/mnt/d through the 9P bridge made the Omega runs ~20x slower than
# the smoke test). Copies the run outputs back to <set>/files/out/.
# WSL has 4 cores: JOBS=4 x THREADS=1 (oversubscribing threads only slowed it down).
# Run from WSL with cwd = repo root:
#   bash 05_selection/scans/baypass/shared_scripts/baypass_local.sh
set -euo pipefail
B=05_selection/scans/baypass
. "${B}/shared_scripts/bp_sets.sh"
S=/home/lican/bp_ot
mkdir -p "${S}"
for SET in demes9 countries5; do
    mkdir -p "${S}/${SET}"
    cp -r "${B}/$(bp_rel ${SET})/files/." "${S}/${SET}/"
done
for STEP in full pod; do
    STEP=${STEP} ROOT=${S} SUBDIR= JOBS=${JOBS:-4} THREADS=${THREADS:-1} bash "${B}/shared_scripts/baypass_run.sh"
done
for SET in demes9 countries5; do
    cp "${S}/${SET}"/out/full_* "${S}/${SET}"/out/pod_* "${B}/$(bp_rel ${SET})/files/out/"
done
echo "baypass_local.sh: outputs copied back to ${B}/<set>/files/out/"
