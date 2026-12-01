# =============================================================================
# run_all.R  Pipeline orchestrator for the Onthophagus taurus analysis
# =============================================================================
# Prerequisites (external, already produced; see the *.sh reference scripts in
# 00_shared_preProcessingAndAnalysis/ and 02_structure/<analysis>/scripts/): Stacks
# populations runs, ADMIXTURE .Q, RADpainter XML, STAR counts. This orchestrator
# sources only the R scripts.
#
# WSL steps are NOT run here (allele_counts.sh, sweepfinder.sh, gone.sh,
# stairway.sh); run_overnight.sh interleaves both lanes. The R scripts that
# PARSE their output fail with a "Run first: bash ..." hint if they have not run.
#
# Run from the repo root  .../Onthophagus :
#   Rscript project_tools/run_all.R                          # everything, in order
#   Rscript project_tools/run_all.R --from selection_scan    # from the scan onward
#   Rscript project_tools/run_all.R --only pca_global summary_stats_global
#   Rscript project_tools/run_all.R --range selection_scan go_enrichment
# IDs are the script basenames. ORDER IS THE RUN ORDER (vector below); it is
# not encoded in any file name (see REORG_PROTOCOL.md).
# =============================================================================

# Keys are the ids used by --from/--only/--range; ORDER IS THE RUN ORDER
# (not lexicographic: 16b must precede the SweepFinder2 shell step, and 17/18
# depend on that step's all_sites_ac.tsv -- see admin_docs/pipeline.md).
all_scripts <- c(
  "subregion_popmap"      = "00_shared_preProcessingAndAnalysis/01_data/scripts/subregion_popmap.R",
  "geo_maps"              = "01_samples/geo_maps/scripts/geo_maps.R",
  "admixture"             = "02_structure/admixture/scripts/admixture.R",
  "import_snps"           = "00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R",
  # 03b needs 04's published PCA to compare against, so it is placed after 04.
  "seq_qc"                = "01_samples/seq_qc/scripts/seq_qc.R",               # G1.3 sequencing/coverage QC (log parsing)
  "pca_global"            = "02_structure/pca_global/scripts/pca_global.R",
  # >>> bash 02_structure/ld_prune_robustness/scripts/admixture_pruned.sh  (WSL)  must run before 03b <<<
  "ld_prune_robustness"   = "02_structure/ld_prune_robustness/scripts/ld_prune_robustness.R",       # G1.1 LD-pruning robustness (reads 04)
  "summary_stats_global"  = "03_summaryStats/summary_stats_global/scripts/summary_stats_global.R",
  "summary_stats_ci"      = "03_summaryStats/summary_stats_ci/scripts/summary_stats_ci.R",       # G1.6 block-bootstrap CIs (reads 03 + 05)
  "radpainter"            = "02_structure/radpainter/scripts/radpainter.R",
  "intracont_usa"         = "02_structure/intracont_usa/scripts/intracont_usa.R",
  "intracont_australia"   = "02_structure/intracont_australia/scripts/intracont_australia.R",
  "neutral_composite"     = "02_structure/neutral_composite/scripts/neutral_composite.R",
  "selection_scan"        = "05_selection/scans/other_metrics/zz_legacy_v0/fst_pbs/scripts/selection_scan.R",
  "gene_models"           = "00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/gene_models.R",
  "gene_level_pbs"        = "05_selection/zz_legacy_geneLevel/gene_level_pbs/scripts/gene_level_pbs.R",
  "pbs_candidates"        = "05_selection/zz_legacy_geneLevel/pbs_candidates/scripts/pbs_candidates.R",
  "go_enrichment"         = "05_selection/zz_legacy_geneLevel/GO_enrichment/scripts/go_enrichment.R",
  "rnaseq_de"             = "05_selection/transcriptomics/zz_legacy/scripts/rnaseq_de.R",
  "sweepfinder_gene_grid" = "05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/scripts/sweepfinder_gene_grid.R",  # builds the GridFile sweepfinder.sh needs
  # >>> bash 05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/scripts/sweepfinder.sh   (WSL)  must run here <<<
  "sweepfinder_clr"       = "05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/scripts/sweepfinder_clr.R",         # G1.9/G2.4 parse CLR + PBS-CLR overlap
  "neutral_noncoding"     = "00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/neutral_noncoding.R",         # G2.2 (reads 16_sweepfinder/Italy/all_sites_ac.tsv)
  "pcadapt_usa"           = "05_selection/scans/other_metrics/pcadapt/scripts/pcadapt_usa.R",                     # intra-USA pcadapt (reads import_snps + neutral_noncoding + scans/ gene tables)
  "folded_sfs"            = "00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/folded_sfs.R",              # G2.1b (reads 17 + all_sites_ac.tsv, all pops)
  # >>> bash 04_demography/gone/scripts/gone.sh   (WSL) here <<<
  "gone_plot"             = "04_demography/gone/scripts/gone_plot.R",               # G2.1a parse GONE Output_Ne_*
  # "stairway_plot" -> 04_demography/stairway_sp2/zz_legacy/ (legacy 2026-10-12, D2-bis)       # G2.1b parse SP2 *.final.summary
  # G2.3/G2.4. abc_design.R builds the DIYABC/fsc2 inputs and runs locally;
  # the simulation itself (abc_diyabc.sh, fsc2_estimate.sh) goes to CCAD --
  # hours to days, and it needs the cluster, so it is NOT in this list.
  "abc_design"            = "06_simulations/abc/scripts/abc_design.R",                 # G2.3/G2.4 scenario + input generation
  # >>> CCAD: 06_simulations/abc/scripts/ccad/abc_diyabc.sh, run per round (R1/R2/R3/R4/R5) <<<
  # Model choice/adequacy is read straight off each round's own output
  # (06_simulations/abc/files/<stage>/run/), not parsed by a run_all.R step -- see the
  # canonical per-round pipeline in admin_docs/notes_wp3_abc_state.md section 6
  # and the asset scripts abc_lda_plot.R / abc_plot_scenarios.R. The step "21"
  # that used to live here (`abc_modelchoice.R`, reading the single big job's
  # `pcaloc1_ACP.txt`) is retired to zz_legacy/monolithic/ along with that job.
  # >>> CCAD: 06_simulations/fsc2/scripts/ccad/fsc2_estimate.sh (fastsimcoal2, winning model) <<<
  "fsc2_model"            = "06_simulations/fsc2/scripts/fsc2_model.R",              # G2.4 parse fit + register reusable model
  # D19 consensus: ABC joint posterior + GONE over cM/Mb on common axes (needs abc R3 and gone calib_noX)
  "consensus_abc_joint"   = "04_demography/consensus/scripts/consensus_abc_joint.R",
  "consensus_gone_points" = "04_demography/consensus/scripts/consensus_gone_points.R",
  "consensus_overlay"     = "04_demography/consensus/scripts/consensus_overlay.R",
  # G1.9/G2.4. Pure post-processing of 12/13/14/16 -- no external step, no
  # cluster; it only needs the CLR branch to have been parsed already.
  "convergence"           = "05_selection/zz_legacy_geneLevel/convergence/scripts/convergence.R"              # G1.9/G2.4 convergence vs non-homology
)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  scripts <- all_scripts
} else if (args[1] == "--from" && length(args) >= 2) {
  idx <- which(names(all_scripts) == args[2])
  if (length(idx) == 0) stop("Unknown module: ", args[2],
    ". Available: ", paste(names(all_scripts), collapse = ", "))
  scripts <- all_scripts[idx:length(all_scripts)]
} else if (args[1] == "--only" && length(args) >= 2) {
  keys <- args[-1]
  bad <- keys[!keys %in% names(all_scripts)]
  if (length(bad) > 0) stop("Unknown modules: ", paste(bad, collapse = ", "))
  scripts <- all_scripts[names(all_scripts) %in% keys]
} else if (args[1] == "--range" && length(args) >= 3) {
  idx1 <- which(names(all_scripts) == args[2])
  idx2 <- which(names(all_scripts) == args[3])
  if (length(idx1) == 0 || length(idx2) == 0) stop("Unknown module(s).")
  scripts <- all_scripts[idx1:idx2]
} else {
  stop("Usage: run_all.R [--from ID] [--only ID [ID...]] [--range ID ID]   (IDs: ", paste(names(all_scripts), collapse = ", "), ")")
}

message("Pipeline will run: ", paste(scripts, collapse = ", "))
message("Start: ", Sys.time(), "\n")

results <- list()
for (s in scripts) {
  message("\n", paste(rep("=", 60), collapse = ""))
  message("Running ", s, "  ", Sys.time())
  message(paste(rep("=", 60), collapse = ""))
  t0 <- Sys.time()
  tryCatch({
    source(s, local = new.env())
    elapsed <- Sys.time() - t0
    results[[s]] <- list(status = "OK", time = elapsed)
    message("Completed ", s, " (", format(elapsed), ")")
  }, error = function(e) {
    elapsed <- Sys.time() - t0
    results[[s]] <<- list(status = "FAILED", error = conditionMessage(e), time = elapsed)
    message("FAILED ", s, ": ", conditionMessage(e))
  })
}

message("\n", paste(rep("=", 60), collapse = ""))
message("Pipeline run complete: ", Sys.time())
message(paste(rep("=", 60), collapse = ""))
for (s in names(results)) {
  r <- results[[s]]
  if (r$status == "OK") {
    message(sprintf("  [OK]     %-28s  %s", s, format(r$time)))
  } else {
    message(sprintf("  [FAILED] %-28s  %s", s, r$error))
  }
}
n_ok <- sum(sapply(results, function(r) r$status == "OK"))
n_fail <- sum(sapply(results, function(r) r$status == "FAILED"))
message(sprintf("\nTotal: %d OK, %d FAILED out of %d modules", n_ok, n_fail, length(results)))
if (n_fail > 0) quit(status = 1)
