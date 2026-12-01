#!/usr/bin/env bash
# baypass_run.sh  BayPass core-model runs for D10 (05_selection/scans/baypass/README.md)
# Same script on WSL and on CCAD; jobs are independent and run JOBS at a time,
# THREADS each (xargs -P), so a whole Serafin node is packed in one SLURM job.
#
#   STEP=omega  core model on geno_<comp>_omega.txt (thinned, 1 SNP per RAD tag),
#               3 seeds per compartment -> omega_<comp>_s<seed>_mat_omega.out
#   STEP=full   every chunk with Omega fixed (seed 1) + contrasts:
#               auto chunks (auto Omega), chr5 (auto Omega and own Omega), X (X Omega)
#   STEP=pod    the PODs written by baypass_pods.R (Omega re-estimated, as in the
#               manual: the POD Omega is the sanity check) + contrasts
#
# Env: STEP (required), SETS (default "demes9 countries5"), BAYPASS (binary),
#      JOBS (parallel runs, default 4), THREADS (per run, default 4), ROOT (dir that
#      holds <set>/ dirs; default the repo path below, cwd = repo root), SUBDIR (input
#      dir inside <set>/: "/files" in the repo, "" on a flat staging copy as on CCAD)
# Outputs: <ROOT>/<set><SUBDIR>/out/<prefix>_*.out  (BayPass summary files)
set -euo pipefail

STEP=${STEP:?set STEP=omega|full|pod}
SETS=${SETS:-"demes9 countries5"}
BAYPASS=${BAYPASS:-/home/lican/software/baypass_public/sources/g_baypass}
JOBS=${JOBS:-4}
THREADS=${THREADS:-4}
REPO_ROOT=05_selection/scans/baypass
ROOT=${ROOT:-${REPO_ROOT}}
SUBDIR=${SUBDIR-/files}
SEEDS="1 2 3"
# in the repo a set's folder depends on its status (bp_sets.sh); staging copies are flat
setdir() { if [ "${ROOT}" = "${REPO_ROOT}" ]; then . "${REPO_ROOT}/shared_scripts/bp_sets.sh"; bp_rel "$1"; else echo "$1"; fi; }

jobs_file=$(mktemp)
for SET in ${SETS}; do
    D="${ROOT}/$(setdir ${SET})${SUBDIR}"; O="${D}/out"; mkdir -p "${O}"
    NPOP=$(wc -l < "${D}/pops.txt")   # BayPass 3.x reads npop from the count file
    case "${STEP}" in
    omega)
        for CP in auto chr5 X; do for S in ${SEEDS}; do
            P="${O}/omega_${CP}_s${S}"
            [ -f "${P}_mat_omega.out" ] || echo "${D}/geno_${CP}_omega.txt|${P}|-seed ${S}" >> "${jobs_file}"
        done; done ;;
    full)
        for G in "${D}"/geno_auto_c*.txt; do
            C=$(basename "${G}" .txt | sed 's/geno_auto_//')
            P="${O}/full_auto_${C}"
            [ -f "${P}_summary_contrast.out" ] || echo "${G}|${P}|-omegafile ${O}/omega_auto_s1_mat_omega.out -contrastfile ${D}/contrasts.txt" >> "${jobs_file}"
        done
        for OM in auto chr5; do
            P="${O}/full_chr5_om${OM}"
            [ -f "${P}_summary_contrast.out" ] || echo "${D}/geno_chr5_c1.txt|${P}|-omegafile ${O}/omega_${OM}_s1_mat_omega.out -contrastfile ${D}/contrasts.txt" >> "${jobs_file}"
        done
        P="${O}/full_X"
        [ -f "${P}_summary_contrast.out" ] || echo "${D}/geno_X_c1.txt|${P}|-omegafile ${O}/omega_X_s1_mat_omega.out -contrastfile ${D}/contrasts.txt" >> "${jobs_file}"
        ;;
    pod)
        for G in "${D}"/pods/G.pod_*; do
            [ -e "${G}" ] || { echo "No PODs in ${D}/pods -- run baypass_pods.R first" >&2; exit 1; }
            CP=${G##*G.pod_}
            P="${O}/pod_${CP}"
            [ -f "${P}_summary_contrast.out" ] || echo "${G}|${P}|-contrastfile ${D}/contrasts.txt" >> "${jobs_file}"
        done ;;
    *) echo "Unknown STEP ${STEP}" >&2; exit 1 ;;
    esac
    echo "${SET}: ${NPOP} groups"
done

N=$(wc -l < "${jobs_file}")
echo "STEP=${STEP}: ${N} runs, ${JOBS} at a time x ${THREADS} threads"
export BAYPASS THREADS
# shellcheck disable=SC2016
xargs -P "${JOBS}" -I{} bash -c '
    IFS="|" read -r G P X <<< "{}"
    t0=$(date +%s)
    "${BAYPASS}" -countdatafile "${G}" -outprefix "${P}" -nthreads "${THREADS}" ${X} > "${P}.log" 2>&1 \
        && echo "  done $(basename "${P}") ($(( $(date +%s) - t0 )) s)" \
        || echo "  FAILED $(basename "${P}") -- see ${P}.log"
' < "${jobs_file}"
rm -f "${jobs_file}"
echo "baypass_run.sh STEP=${STEP} finished"
