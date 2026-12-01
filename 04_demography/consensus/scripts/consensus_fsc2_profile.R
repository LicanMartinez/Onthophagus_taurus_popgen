# consensus_fsc2_profile.R  Collect the fastsimcoal2 founding-time profile (PLAN D19, phase 2).
#
# One row per profile point x run from runs/<point>/run<NN>/OT/OT.bestlhoods (fetched
# from Serafin, fsc2_profile.slurm). Per point the best run is kept. MaxEstLhood is
# log10; it is converted to natural log. Sizes come out of fsc2 in genes and are
# halved to diploid Ne, the unit of ABC and GONE.
# Profile curves: max lnL vs the fixed T (flat = the SFS cannot date that founding),
# and the best founder size / current size vs T (the ridge). The spread across runs
# within a point is kept: it is the convergence check (fastsimcoal2 skill, s.13).
#
# Inputs:  04_demography/consensus/files/fsc2_profile/runs/
# Outputs: 04_demography/consensus/files/fsc2_profile/{fsc2_profile_runs,fsc2_profile_best}.tsv
#          04_demography/consensus/results/fsc2_profile.{pdf,png}
#
#   Rscript 04_demography/consensus/scripts/consensus_fsc2_profile.R

source("project_tools/config.R")

base <- file.path(dir_consensus, "fsc2_profile")
fs <- Sys.glob(file.path(base, "runs", "*", "run*", "OT", "OT.bestlhoods"))
stopifnot(length(fs) > 0)
runs <- do.call(rbind, lapply(fs, function(f) {
  x <- read.table(f, header = TRUE, check.names = FALSE)
  names(x) <- sub("\\$$", "", names(x))
  pt <- basename(dirname(dirname(dirname(f))))
  data.frame(point = pt, run = basename(dirname(dirname(f))),
             profiled = ifelse(substr(pt, 1, 1) == "U", "North America", "Australia"),
             T_fixed = as.integer(sub(".*_T", "", pt)),
             TU = if ("TFU" %in% names(x)) x$TFU else as.integer(sub(".*_T", "", pt)),
             TA = if ("TFA" %in% names(x)) x$TFA else as.integer(sub(".*_T", "", pt)),
             NITA = x$NITA / 2, NAUS = x$NAUS / 2, NUSA = x$NUSA / 2, NBA = x$NBA / 2, NBU = x$NBU / 2,
             lnL = x$MaxEstLhood * log(10), lnL_obs = x$MaxObsLhood * log(10))
}))
best <- do.call(rbind, lapply(split(runs, runs$point), function(d) {
  b <- d[which.max(d$lnL), ]
  b$n_runs <- nrow(d); b$lnL_sd_top5 <- sd(sort(d$lnL, decreasing = TRUE)[1:min(5, nrow(d))])
  b
}))
best <- best[order(best$profiled, best$T_fixed), ]
best$dlnL <- ave(best$lnL, best$profiled, FUN = function(v) v - max(v))
write.table(runs, file.path(base, "fsc2_profile_runs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(best, file.path(base, "fsc2_profile_best.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(best[, c("point", "TU", "TA", "NBA", "NBU", "NAUS", "NUSA", "NITA", "dlnL", "lnL_sd_top5")], digits = 4)

# ridge: for each profiled invader, its own founder size and current size vs its fixed T
ba <- best[best$profiled == "Australia", ]; bu <- best[best$profiled == "North America", ]
rid <- rbind(   # either family may be missing while the array is still running
  if (nrow(ba)) data.frame(invader = "Australia", T = ba$TA, Ne_after = ba$NBA, Ne_now = ba$NAUS, dlnL = ba$dlnL),
  if (nrow(bu)) data.frame(invader = "North America", T = bu$TU, Ne_after = bu$NBU, Ne_now = bu$NUSA, dlnL = bu$dlnL))
write.table(rid, file.path(base, "fsc2_profile_ridge.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p1 <- ggplot(runs, aes(T_fixed, lnL - ave(lnL, profiled, FUN = max))) +
  geom_jitter(width = 1, colour = "grey60", size = 0.6) +
  geom_line(data = best, aes(T_fixed, dlnL)) + geom_point(data = best, aes(T_fixed, dlnL)) +
  geom_hline(yintercept = -2, linetype = 2) + facet_wrap(~profiled) +
  coord_cartesian(ylim = c(min(-20, min(best$dlnL)), 0)) +
  labs(x = "fixed founding time (generations)", y = "lnL - max (grey: every run)") + theme_bw(base_size = 9)
p2 <- ggplot(tidyr::pivot_longer(rid, c(Ne_after, Ne_now)), aes(T, value, colour = name)) +
  geom_line() + geom_point() + scale_y_log10() + facet_wrap(~invader) +
  labs(x = "fixed founding time (generations)", y = "best Ne (diploid)", colour = NULL) + theme_bw(base_size = 9)
p <- p1 / p2 + patchwork::plot_annotation(title = "fastsimcoal2 profile over founding time (dashed: 2 lnL units)")
ggsave(file.path(dir_consensus_res, "fsc2_profile.pdf"), p, width = 9, height = 7)
ggsave(file.path(dir_consensus_res, "fsc2_profile.png"), p, width = 9, height = 7, dpi = 200)
