# consensus_gone_points.R  GONE trajectories over the cM/Mb grid, reduced to the common axes.
#
# One point per invader x cM/Mb (calib_noX grid, 1.00-6.00 by 0.25):
#   T          bottleneck date from gone_calib.R (sliding window, L = 11; reused, not recomputed)
#   Ne_before  Ne at the older edge of that window
#   Ne_after   Ne at the trough after the drop
#   Ne_10      Ne at generation 10 (the youngest generation GONE measures, 1/(2 hc))
# The rate is a nuisance parameter here: changing it slides the trajectory in time,
# so the cloud of points is GONE's own "ridge". The dates were the calibration
# target against ABC (D2-bis), so only the Ne axes are evidence independent of ABC.
#
# Inputs:  04_demography/gone/files/calib_noX/{gone_calib_dates.csv, Output_Ne_<POP>_cM<X>}
#          Dense grid (1.75-4.875 by 0.125, plus the coarse points): OT_GONE_TAG=_noX_dense reads
#          04_demography/gone/files/calib_noX_dense/ and writes gone_points_noX_dense.tsv
# Outputs: 04_demography/consensus/files/gone_points.tsv
#
#   Rscript 04_demography/consensus/scripts/consensus_gone_points.R

source("project_tools/config.R")

dts <- read.csv(file.path(dir_gone_calib, "gone_calib_dates.csv"))
dts <- dts[dts$L == params$gone_calib_L[1], ]
ne_at <- function(pop, cm, g) {
  fs <- list.files(dir_gone_calib, paste0("^Output_Ne_", pop, "_cM"))   # names mix "3.00" and "3.125" (dense grid)
  f <- file.path(dir_gone_calib, fs[abs(as.numeric(sub(".*_cM", "", fs)) - cm) < 1e-9])
  x <- read.table(f, skip = 1, header = TRUE)
  x$Geometric_mean[x$Generation == g]
}
dts$Ne_10 <- mapply(ne_at, dts$pop, dts$cMMb, 10)
out <- data.frame(invader = ifelse(dts$pop == "USA", "North America", dts$pop), cMMb = dts$cMMb,
                  T = dts$gen_bottleneck, Ne_before = dts$Ne_before, Ne_after = dts$Ne_bottleneck,
                  gen_trough = dts$gen_trough, Ne_10 = dts$Ne_10,
                  in_range = dts$cMMb >= params$gone_cmmb_sens[1] & dts$cMMb <= params$gone_cmmb_sens[2],
                  canonical = abs(dts$cMMb - params$gone_cmmb_canon) < 1e-9)
write.table(out, file.path(dir_consensus, if (gone_tag == "_noX") "gone_points.tsv" else paste0("gone_points", gone_tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(out[out$canonical, ], digits = 4)
