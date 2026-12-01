# branch_c2_vs_all.R  The other branch approach next to ZCA on demes10: BayPass C2 of each invasive country against
# all the other demes (aus_vs_all = 3 Australian demes +1, the other 7 -1; usa_vs_all likewise), already in the demes10
# core runs (deme_sets/demes10/files/baypass_snps.tsv.gz, POD-calibrated). Tracks: Australia ZCA, Australia C2 vs all,
# North America ZCA, North America C2 vs all, each with its RAD-tag local score hanging below (c2_peaks.R, automatic ids
# CX1_..CX4_ in track order), in their own output root so files/c2only/ is not touched.
# The per-deme one-vs-all (each invasive deme against the other 9) needs new BayPass contrast runs (CCAD), not done here.
# Outputs: accessory_plots/c2_vs_all/{c2only_manhattan_hanging[_blue]_zca_vs_all_only.png, files/c2only/*}
# Run from the repo root (after branch_zca.R): Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_c2_vs_all.R

S <- "05_selection/scans/baypass/shared_scripts"; B <- "05_selection/scans/baypass/pop_branches_demes10"
O <- file.path(B, "accessory_plots/c2_vs_all"); dir.create(O, recursive = TRUE, showWarnings = FALSE)
trk <- c(zca_aus = "Australia ZCA", aus_vs_all = "Australia C2 vs all", zca_usa = "North America ZCA", usa_vs_all = "North America C2 vs all")
env <- c(OT_C2_SET = "demes10", OT_C2_OUT = O, OT_C2_RUN = "zca_vs_all", OT_C2_BP = file.path(B, "files/baypass_snps_zca.tsv.gz"),
         OT_C2_EXTRA = paste(names(trk), collapse = ","), OT_C2_EXTRA_LAB = paste(trk, collapse = ","), OT_C2_STAT = "stat",
         OT_C2_NO90 = "1", OT_C2_ID_ONLY = "1", OT_C2_LAB_ABOVE = "1", OT_LS_LINE = "1", OT_C2_ACC = "accessory_plots", OT_C2_ONLY_EXTRA = "1")
run <- function(script) { do.call(Sys.setenv, as.list(env)); on.exit(Sys.unsetenv(names(env)))
  message("== ", script); if (system2(file.path(R.home("bin"), "Rscript"), file.path(S, script)) != 0) stop(script, " failed") }
run("c2_peaks.R"); run("c2_panel.R")
message("branch_c2_vs_all.R completed successfully")
