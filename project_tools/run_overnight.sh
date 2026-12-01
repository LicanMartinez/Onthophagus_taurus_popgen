#!/usr/bin/env bash
# run_overnight.sh  Unattended overnight compute batch (Molecular Ecology revision)
# -----------------------------------------------------------------------------
# Runs from Git Bash on Windows, in the repo root .../Onthophagus:
#   bash project_tools/run_overnight.sh
#
# It drives BOTH toolchains -- Rscript on Windows and bash inside WSL -- from a
# single serial queue, and writes project_tools/out/overnight/REPORT.md at the end.
#
# THREE DESIGN CONSTRAINTS, ALL MEASURED ON THIS MACHINE (2026-08-10)
# 1. STRICTLY SERIAL. Host RAM is 11.8 GB and WSL alone may take ~5.9 GB, while
#    module 10 (snpR smoothing over 96k SNPs) needs several GB of its own.
#    Running the R and WSL lanes concurrently risks an OOM at 3 a.m.
# 2. DISK GUARD. C: has ~14 GB free and D: ~20 GB (98% full), and the WSL VHDX
#    grows against C:. Every job is preceded by a free-space check; a job that
#    would run too close to the edge is skipped, and the QUEUE CONTINUES.
# 3. CONTINUE ON FAILURE. One broken job must not cost the whole night, so each
#    is wrapped and its status recorded rather than aborting the run.
#
# Ordering is by priority: cheap-and-certain first, then demography (the
# editor's central request), then the G1.2 clamp variants, then the expendable
# tail. If the night runs out, what is lost is the tail.

ROOT_WIN="$(pwd)"
ROOT_WSL="/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
LOGDIR="project_tools/out/overnight"
STATUS="${LOGDIR}/status.tsv"
REPORT="${LOGDIR}/REPORT.md"
MIN_FREE_GB=4

export PATH="${PATH}:/c/Program Files/R/R-4.3.1/bin"

mkdir -p "${LOGDIR}"
printf 'job\tstatus\tseconds\tlog\n' > "${STATUS}"

BATCH_START=$(date +%s)
echo "=============================================================="
echo " Overnight batch started $(date '+%F %T')"
echo " Root: ${ROOT_WIN}"
echo "=============================================================="

free_gb() {   # free_gb <wsl-mount>  -> integer GB available
    wsl -e bash -lc "df -BG --output=avail '$1' 2>/dev/null | tail -1 | tr -dc '0-9'" 2>/dev/null
}

record() {    # record <job> <status> <seconds> <log>
    printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" >> "${STATUS}"
}

# run_job <name> <command...>   (command is exec'd via env, so it may be
# prefixed with VAR=VAL assignments)
run_job() {
    local NAME="$1"; shift
    local LOG="${LOGDIR}/${NAME}.log"

    local FREE_C FREE_D
    FREE_C=$(free_gb /mnt/c); FREE_D=$(free_gb /mnt/d)
    FREE_C=${FREE_C:-99}; FREE_D=${FREE_D:-99}
    if [ "${FREE_C}" -lt "${MIN_FREE_GB}" ] || [ "${FREE_D}" -lt "${MIN_FREE_GB}" ]; then
        echo "[SKIP] ${NAME} -- low disk (C:=${FREE_C}G D:=${FREE_D}G, need ${MIN_FREE_GB}G)"
        record "${NAME}" "SKIPPED_DISK" 0 "${LOG}"
        return 0
    fi

    echo "--------------------------------------------------------------"
    echo "[RUN ] ${NAME}  ($(date '+%T'), C:=${FREE_C}G D:=${FREE_D}G)"
    local T0 T1 RC
    T0=$(date +%s)

    # No pipe here on purpose: piping to tee/tail would make $? the exit status
    # of the LAST pipeline element, silently reporting every failed job as OK.
    env "$@" > "${LOG}" 2>&1
    RC=$?

    T1=$(date +%s)
    local SECS=$((T1 - T0))
    if [ "${RC}" -eq 0 ]; then
        echo "[ OK ] ${NAME}  (${SECS}s)"
        record "${NAME}" "OK" "${SECS}" "${LOG}"
    else
        echo "[FAIL] ${NAME}  (${SECS}s, rc=${RC}) -- see ${LOG}"
        tail -5 "${LOG}" | sed 's/^/       | /'
        record "${NAME}" "FAILED" "${SECS}" "${LOG}"
    fi
    return 0
}

# Convenience wrappers so the queue below reads as a list of intentions.
r_job() {    # r_job <name> <script.R> [ENV=VAL ...]
    local NAME="$1" SCRIPT="$2"; shift 2
    if [ ! -f "${SCRIPT}" ]; then
        echo "[SKIP] ${NAME} -- ${SCRIPT} not written yet"
        record "${NAME}" "SKIPPED_MISSING" 0 "${LOGDIR}/${NAME}.log"
        return 0
    fi
    run_job "${NAME}" "$@" Rscript "${SCRIPT}"
}

wsl_job() {  # wsl_job <name> <script.sh> [ENV=VAL ...]
    local NAME="$1" SCRIPT="$2"; shift 2
    if [ ! -f "${SCRIPT}" ]; then
        echo "[SKIP] ${NAME} -- ${SCRIPT} not written yet"
        record "${NAME}" "SKIPPED_MISSING" 0 "${LOGDIR}/${NAME}.log"
        return 0
    fi
    local ENVPREFIX=""
    for kv in "$@"; do ENVPREFIX="${ENVPREFIX}${kv} "; done
    run_job "${NAME}" wsl -e bash -lc "cd ${ROOT_WSL} && ${ENVPREFIX}bash ${SCRIPT}"
}

# =============================================================================
# STAGE 1 -- cheap and certain (~5 min)
# =============================================================================
r_job "seq_qc"         "01_samples/seq_qc/scripts/seq_qc.R"
r_job "neutral_dataset" "00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/neutral_noncoding.R"
r_job "03_folded_sfs"     "00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/folded_sfs.R"

# =============================================================================
# STAGE 2 -- demography: GONE (the user's stated priority)
# 3 populations at the primary cM/Mb + 2 sensitivity runs on USA.
# =============================================================================
wsl_job "gone"         "04_demography/gone/scripts/gone.sh"
r_job   "gone_plot"    "04_demography/gone/scripts/gone_plot.R"

# =============================================================================
# STAGE 3 -- demography: Stairway Plot 2 (ninput=200, ~1200 java runs per pop)
# =============================================================================
# legacy 2026-10-12 (D2-bis): wsl_job "stairwayplot" "04_demography/stairway_sp2/zz_legacy/scripts/stairway.sh"
# legacy 2026-10-12 (D2-bis): r_job "sp2_plot" "04_demography/stairway_sp2/zz_legacy/scripts/stairway_plot.R"

# =============================================================================
# STAGE 4 -- G1.2 clamp variants, into their own results trees.
# Module 14 (GOfuncR, ~1 h) is deliberately NOT run per variant: the GO
# enrichment is not needed to choose between them, and it can be run once
# afterwards on whichever variant wins.
# =============================================================================
for CLAMP in fst fst_pbs; do
    r_job "08_${CLAMP}_10_scan"       "05_selection/scans/other_metrics/zz_legacy_v0/fst_pbs/scripts/selection_scan.R"     "OT_FST_CLAMP=${CLAMP}"
    r_job "09_${CLAMP}_12_gene_pbs"   "05_selection/zz_legacy_geneLevel/gene_level_pbs/scripts/gene_level_pbs.R"     "OT_FST_CLAMP=${CLAMP}"
    r_job "10_${CLAMP}_13_candidates" "05_selection/zz_legacy_geneLevel/pbs_candidates/scripts/pbs_candidates.R" "OT_FST_CLAMP=${CLAMP}"
    r_job "11_${CLAMP}_16_clr"        "05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/scripts/sweepfinder_clr.R"    "OT_FST_CLAMP=${CLAMP}"
done

# =============================================================================
# STAGE 5 -- expendable tail. Skipped automatically if not yet written.
# =============================================================================
r_job   "diversity_ci"   "03_summaryStats/summary_stats_ci/scripts/summary_stats_ci.R"
wsl_job "single_snp"     "00_shared_preProcessingAndAnalysis/02_populations/scripts/populations_singleSNP.sh"

# =============================================================================
# REPORT
# =============================================================================
BATCH_END=$(date +%s)
TOTAL=$((BATCH_END - BATCH_START))

{
    echo "# Overnight batch report"
    echo
    echo "- Started: $(date -d "@${BATCH_START}" '+%F %T' 2>/dev/null || echo "${BATCH_START}")"
    echo "- Finished: $(date '+%F %T')"
    echo "- Total wall time: $((TOTAL / 3600))h $(((TOTAL % 3600) / 60))m"
    echo
    echo "## Job status"
    echo
    echo "| job | status | time |"
    echo "|---|---|---|"
    tail -n +2 "${STATUS}" | while IFS=$'\t' read -r j s sec l; do
        printf '| %s | %s | %sm %ss |\n' "$j" "$s" "$((sec / 60))" "$((sec % 60))"
    done
    echo

    emit_csv() {   # emit_csv <title> <path>
        if [ -f "$2" ]; then
            echo "## $1"; echo; echo '```'; cat "$2"; echo '```'; echo
        fi
    }
    emit_csv "GONE — recent Ne by population and cM/Mb" "04_demography/gone/files/countries/gone_summary.csv"
    emit_csv "GONE — SNPs used"                         "04_demography/gone/files/countries/gone_snp_counts.tsv"
    emit_csv "Stairway Plot 2 — Ne trajectory summary"  "04_demography/stairway_sp2/zz_legacy/out/sp2_summary.csv"
    emit_csv "Folded SFS inputs (nseq, L, seg. sites)"  "00_shared_preProcessingAndAnalysis/03_furtherProcessing/sfs/sfs_summary.csv"
    emit_csv "Sequencing QC — per dataset"              "01_samples/seq_qc/files/dataset_summary.csv"

    echo "## G1.2 clamp variants — candidate gene counts"
    echo
    echo "| clamp | candidate genes (>3 SD) | cherry-picked |"
    echo "|---|---|---|"
    for D in "05_selection/zz_legacy_geneLevel/pbs_candidates/files/clampNone" \
             "05_selection/zz_legacy_geneLevel/pbs_candidates/files/clampFst" \
             "05_selection/zz_legacy_geneLevel/pbs_candidates/files/clampFstPbs"; do
        LABEL="${D##*candidates}"; LABEL="${LABEL:-  (none)}"
        F="${D}/candidates.rds"
        if [ -f "${F}" ]; then
            Rscript -e "x <- readRDS('${F}'); cat('| ${LABEL} |', nrow(x\$genes_plot_data), '|', nrow(x\$cherryPicked_genes), '|\n')" 2>/dev/null \
                || echo "| ${LABEL} | (unreadable) | |"
        fi
    done
    echo
    echo "> The candidate set is expected to CHANGE between variants: module 13"
    echo "> standardises PBS per chromosome, so flooring negatives raises the mean"
    echo "> and shrinks the SD. Compare the gene lists, not the figures."
    echo
    echo "## Next"
    echo
    echo 'Open `04_demography/gone/results/countries/gone_trajectories.png` and'
    echo '`04_demography/stairway_sp2/zz_legacy/out/sp2_trajectories.png` first — the key check is'
    echo 'whether the North American bottleneck comes out more severe than the'
    echo 'Australian one, consistent with the published private-allele pattern.'
} > "${REPORT}"

echo "=============================================================="
echo " Batch finished in $((TOTAL / 3600))h $(((TOTAL % 3600) / 60))m"
echo " Report: ${REPORT}"
echo "=============================================================="
cat "${STATUS}"
