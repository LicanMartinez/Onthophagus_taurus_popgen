# summarize_outputs.R  Check which pipeline outputs are present
# Run: Rscript project_tools/summarize_outputs.R   (from the repo root .../Onthophagus)
# Writes project_tools/out/pipeline_status.txt with [OK]/[MISS] per expected output.
#
# WHY THIS PROBES results/ AND NOT assets/   (changed 2026-08-11, WP0)
# ---------------------------------------------------------------------------
# The previous version used save_asset() as an existence probe on 7 lines. That
# conflated two different questions -- "did the computation run?" and "has the
# publication figure been rendered?" -- and it is about to break: WP4 moves all
# asset writing out of the compute modules into thin renderers under
# manuscript/Resubmission/assets/scripts/. The moment that lands, every
# asset-probing line turns into a FALSE [MISS] while the pipeline is in fact
# complete. So: this checker now asks only the first question, and probes each
# module's own results/NN_*/ intermediates.
#
# Corollary rule (see admin_docs/STANDARDS.md): every module must persist at
# least one file under results/NN_*/. Modules 06 and 09 currently do not -- they
# only ever wrote assets -- so they are listed under `no_results_yet` below and
# reported as [TODO] rather than counted as failures. WP4 must give them a
# results/ intermediate for their renderers to read; delete them from that list
# and add them to `expected` when it does.
#
# Clamp variants: dir_selection_scan/gene_pbs/pbs_candidates follow OT_FST_CLAMP (see clamp_tag in
# config.R), so running this with a clamp set checks THAT variant's tree.

source("project_tools/config.R")

# --- what each module must leave behind in results/ --------------------------
expected <- list(
  "geo_maps"            = file.path(dir_geo_maps, "maps.rds"),
  "admixture"           = file.path(dir_admix_set("maf5"), "admixture_long.rds"),
  "import_snps"         = file.path(dir_snpr, c("snps_maf05.rds", "snps_maf01.rds",
                                                 "snps_usa.rds", "snps_aus.rds")),
  "seq_qc"             = file.path(dir_seq_qc, c("per_sample.csv",
                                                  "dataset_summary.csv",
                                                  "seq_qc.rds")),
  "pca_global"          = file.path(dir_pca_global, "pca.rds"),
  # G1.1: the three pruned snpR objects, the CV grid and the comparison table.
  "neutral_ld_prune"   = c(file.path(dir_ld_prune,
                                 paste0("snps_", names(params$ld_prune_tags), ".rds")),
                               file.path(dir_ld_prune, c("pca_metrics.csv",
                                                    "cv_error.csv",
                                                    "ld_prune_summary.csv",
                                                    "ld_prune.rds"))),
  "summary_stats"       = file.path(dir_summary_stats, c("summstats.rds",
                                                 "stats_table_maf01.tsv")),
  "diversity_ci"       = file.path(dir_summary_stats_ci, c("diversity_ci.csv",
                                                  "diversity_ci.rds")),
  "intracont_usa"       = file.path(dir_intracont_usa, "usa.rds"),
  "intracont_aus"       = file.path(dir_intracont_aus, "australia.rds"),
  "selection_scan"      = file.path(dir_selection_scan, "pbs.rds"),
  "go_transfer"         = file.path(dir_gene_models, "go.rds"),
  "gene_level_pbs"      = file.path(dir_gene_pbs, "gene_pbs.rds"),
  "pbs_candidates"      = file.path(dir_pbs_candidates, "candidates.rds"),
  "go_enrichment"       = file.path(dir_go_enrichment, "PBS_GO_sigma50kb_gaussian_moreThan9snps.txt"),
  "rnaseq_de"           = file.path(dir_rnaseq_de, "DE_Fst_table_no_filter.csv"),

  # --- revision branches ------------------------------------------------------
  # 16b builds the GridFile that the WSL SweepFinder2 step consumes; 16_*_clr.R
  # parses the results back. The .sh outputs live per population.
  "gene_grid"          = file.path(dir_sweepfinder_grid, "gene_midpoints.rds"),
  "allele_counts_sh"       = file.path(dir_allele_counts, params$gone_pops, "all_sites_ac.tsv"),
  "clr"                 = c(file.path(dir_sweepfinder, "clr_data.rds"),
                               file.path(dir_sweepfinder, "gene_clr.rds"),
                               file.path(dir_sweepfinder, sfx("pbs_clr_overlap.csv"))),
  "neutral_dataset"     = file.path(dir_neutral_noncoding, c("genic_ranges.txt",
                                                 "noncoding_sites.tsv",
                                                 "neutral_summary.rds")),
  "folded_sfs"          = c(file.path(dir_sfs, paste0(params$gone_pops, ".blueprint")),
                               file.path(dir_sfs, "sfs_summary.rds")),
  "gone"                = file.path(dir_gone, c("ne_recent.csv", "gone_summary.csv")),
  # Stairway Plot 2 moved to 04_demography/stairway_sp2/zz_legacy/ (2026-10-12, D2-bis).
  "gone_calib"          = file.path(dir_gone_calib, c("gone_calib_scores.csv", "gone_calib_choice.csv",
                                                      "fig_gone_calib.png")),

  # G2.3/G2.4. Split into design (local, cheap) and results (CCAD, hours-days)
  # so a [MISS] says which half is outstanding instead of just "ABC not done".
  # Per-round layout since 2026-09-03 (see admin_docs/notes_wp3_abc_tree_diagram.md):
  # 06_simulations/abc/files/<stage>/{header.txt,run/,lda_prior/,lda_post/,...}, one
  # folder per round, not a single shared modelchoice_out.* pair any more.
  "abc_design"          = c(file.path(dir_abc, c("design.json",
                                                   "abc_stages.csv",
                                                   "abc_design.rds")),
                               file.path(dir_abc, "R1", "headerRF.txt")),
  "abc_modelchoice"     = file.path(dir_abc, c("R1", "R2", "R3"), "run",
                                       "modelchoice_out.predictions"),
  "fsc2_estimate"       = file.path(dir_fsc2, c("fsc2_params.csv",
                                                 "fsc2_fit.rds")),
  # The reusable model is the actual deliverable of module 22 (the PBS null
  # depends on it, not on the parameter table), so it is probed explicitly.
  "fsc2_reusable_model" = file.path(dir_fsc2, "reusable",
                                       c("OT_best.par", "simulate.sh")),
  "convergence"         = file.path(dir_convergence, sfx(c("convergence.rds",
                                                     "convergence.txt")))
)

# Modules that today write ONLY publication assets and no results/ intermediate.
# Reported as [TODO], not [MISS]; see the header note.
no_results_yet <- c(
  "radpainter"      = "writes only assets ancestry_heatmap_dendro_* (needs a 02_structure/radpainter/files/ intermediate for fig_ancestry_heatmap.R)",
  "neutral_composite" = "writes only assets pca_plots_maps_2x2_* + 2 .docx (needs a 02_structure/neutral_composite/files/ intermediate for fig_pca_maps.R)"
)

# --- report -------------------------------------------------------------------
lines <- c(paste0("Pipeline output status  ", Sys.time()),
           paste0("Fst/PBS clamp variant: ", params$fst_clamp,
                  if (nzchar(clamp_sfx)) paste0("  (dirs tagged '", clamp_tag, "')") else ""),
           "Probes results/ only -- publication assets are checked by the renderers (WP4).",
           "")
n_ok <- 0; n_tot <- 0; missing <- character(0)
for (mod in names(expected)) {
  lines <- c(lines, paste0("== ", mod, " =="))
  for (f in expected[[mod]]) {
    n_tot <- n_tot + 1
    ok <- file.exists(f)
    if (ok) n_ok <- n_ok + 1 else missing <- c(missing, f)
    lines <- c(lines, sprintf("  [%s] %s", ifelse(ok, "OK  ", "MISS"), f))
  }
}

lines <- c(lines, "", "== not yet persisted to results/ (WP4) ==")
for (mod in names(no_results_yet)) {
  lines <- c(lines, sprintf("  [TODO] %-22s %s", mod, no_results_yet[[mod]]))
}

lines <- c(lines, "",
           sprintf("Total present: %d / %d (%.0f%%)", n_ok, n_tot, 100 * n_ok / n_tot))
if (length(missing)) {
  lines <- c(lines, "", "Missing:", paste0("  ", missing))
}

out <- "project_tools/out/pipeline_status.txt"
writeLines(lines, out)
cat(paste(lines, collapse = "\n"), "\n")
message("\nSaved: ", out)
