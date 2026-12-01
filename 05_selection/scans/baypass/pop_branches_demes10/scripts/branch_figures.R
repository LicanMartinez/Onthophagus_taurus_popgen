# branch_figures.R  Runs the shared C2-only figure scripts on the country-level ZCA (zca_aus, zca_usa) with the
# pop_branches settings, so the canonical figures can be regenerated in one call:
#   c2_panel.R twice: ZCA alone (canonical manhattans c2only_manhattan_hanging[_blue]_zca_only.png in the root) and next to
#     the two C2 tracks (comparison, accessory_plots/); then the label editor, the zooms (accessory_plots/c2only_zooms_zca/,
#     with the RNA-seq ZCA track) and their PDF.
# Settings: ids only, no 90 % tier, labels placed by hand (files/c2only/c2_label_positions.tsv, from c2_label_editor.html; Lican 2026-10-23),
#   local score drawn as a line with the 95 / 99 % tags as filled points, strips "Australia" / "North America" and "ZCA".
# Run from the repo root (after c2_peaks.R, branch_ids.R and rna_zca.R):
#   Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_figures.R

S <- "05_selection/scans/baypass/shared_scripts"; B <- "05_selection/scans/baypass/pop_branches_demes10"
env <- c(OT_C2_SET = "demes10", OT_C2_OUT = B, OT_C2_RUN = "zca", OT_C2_BP = file.path(B, "files/baypass_snps_zca.tsv.gz"),
         OT_C2_EXTRA = "zca_aus,zca_usa", OT_C2_EXTRA_LAB = "Australia,North America", OT_C2_STAT = "ZCA",
         OT_C2_NO90 = "1", OT_C2_ID_ONLY = "1", OT_LS_LINE = "1", OT_C2_ACC = "accessory_plots",
         OT_ZOOM_EXTRA = file.path(B, "files/c2only/zoom_extra.tsv"), OT_ZOOM_RNA = file.path(B, "files/rna_zca_zoom.tsv"),
         OT_ZOOM_RNA_LAB = "RNA ZCA\\n-log10 p", OT_ZOOM_STAT = "ZCA E[z²]")
run <- function(script, extra = character(0)) { e <- c(env, extra)
  old <- Sys.getenv(names(e), unset = NA, names = TRUE); do.call(Sys.setenv, as.list(e))
  on.exit({ Sys.unsetenv(names(e)); k <- !is.na(old); if (any(k)) do.call(Sys.setenv, as.list(old[k])) })
  message("== ", script); st <- system2(file.path(R.home("bin"), "Rscript"), file.path(S, script))
  if (st != 0) stop(script, " failed") }
run("c2_panel.R", c(OT_C2_ONLY_EXTRA = "1"))
run("c2_panel.R")
run("c2_label_editor.R", c(OT_C2_LABEL_TABLE = file.path(B, "files/c2only/c2_label_table_zca_only.tsv")))
run("c2_zooms.R")
run("c2_zooms_pdf.R")
# manuscript version (Fig S10): the same zooms without the RNA-seq track, in accessory_plots/c2only_zooms_zca_noRNA/
run("c2_zooms.R", c(OT_C2_RUN = "zca_noRNA", OT_ZOOM_RNA = ""))
run("c2_zooms_pdf.R", c(OT_C2_RUN = "zca_noRNA"))
message("branch_figures.R completed successfully")
