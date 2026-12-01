# branch_subpops_manhattan.R  Variant of the canonical hanging manhattan with the per-deme ZCA next to each country
# (Australia: zca_aus, then West, East, Canberra; North America: zca_usa, then Florida, east, Midwest), to see whether a
# country-level signal (e.g. the dsx flank, N4b) is carried by one deme. Peaks and local score recomputed for every
# track with c2_peaks.R (automatic ids CX1_.. CX8_ in track order; no curation) in their own output root, so the
# canonical files/c2only/ is not touched.
# Outputs: accessory_plots/zca_subpops/{c2only_manhattan_hanging[_blue]_zca_subpops_only.png, files/c2only/*}
# Run from the repo root (after branch_zca.R): Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_subpops_manhattan.R

S <- "05_selection/scans/baypass/shared_scripts"; B <- "05_selection/scans/baypass/pop_branches_demes10"
O <- file.path(B, "accessory_plots/zca_subpops"); dir.create(O, recursive = TRUE, showWarnings = FALSE)
trk <- c(zca_aus = "Australia", zca_ausW = "Aus West", zca_ausE = "Aus East", zca_ausC = "Canberra",
         zca_usa = "North America", zca_fl = "Florida", zca_usae = "USA east", zca_mw = "Midwest")
env <- c(OT_C2_SET = "demes10", OT_C2_OUT = O, OT_C2_RUN = "zca_subpops", OT_C2_BP = file.path(B, "files/baypass_snps_zca.tsv.gz"),
         OT_C2_EXTRA = paste(names(trk), collapse = ","), OT_C2_EXTRA_LAB = paste(trk, collapse = ","), OT_C2_STAT = "ZCA",
         OT_C2_NO90 = "1", OT_C2_ID_ONLY = "1", OT_C2_LAB_ABOVE = "1", OT_LS_LINE = "1", OT_C2_ACC = "accessory_plots", OT_C2_ONLY_EXTRA = "1")
run <- function(script) { do.call(Sys.setenv, as.list(env)); on.exit(Sys.unsetenv(names(env)))
  message("== ", script); if (system2(file.path(R.home("bin"), "Rscript"), file.path(S, script)) != 0) stop(script, " failed") }
run("c2_peaks.R"); run("c2_panel.R")
message("branch_subpops_manhattan.R completed successfully")
