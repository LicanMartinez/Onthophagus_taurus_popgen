# consensus_fsc2_profile_fig.R  The fsc2 founding-time profile, drawn so the envelope can be read off it (PLAN D19, 2026-10-28).
#
# Top: for each fixed founding time (U_T*: North America, A_T*: Australia) the best lnL of each of its 20 runs
#      (points), the best of the point (line), and the cut = global best - D x between-run noise (dashed).
#      Points whose best clears the cut form the profile interval of the founding time.
# Bottom: per-point (conditional) envelopes: the ECM vectors of that point within D x noise of the point's own best,
#      as Ne-trajectory bands (2.5-97.5 %), one colour per founding time; only points inside the profile interval.
#      The global envelope of consensus_ms_figures.R is the union of these, cut from the global best.
#
# Inputs:  files/fsc2_profile/runs/<point>/run<NN>/OT/OT.{bestlhoods,brent_lhoods}
# Outputs: results/ms/FigS_fsc2_profile.{png,pdf,svg} (log Ne), FigS_fsc2_profile_linear.* (linear Ne, gen >= 10)
#          Bottom bands: 2.5-97.5 % with the median as a solid line.
#
#   Rscript 04_demography/consensus/scripts/consensus_fsc2_profile_fig.R

source("project_tools/config.R")
source("04_demography/consensus/scripts/consensus_helpers.R")

DMULT <- as.numeric(Sys.getenv("OT_FSC2_DMULT", "2"))
base <- file.path(dir_consensus, "fsc2_profile", "runs")
out  <- file.path(dir_consensus_res, "ms"); dir.create(out, FALSE, TRUE)
gg <- 1:200

best <- fsc2_read(Sys.glob(file.path(base, "*", "run*", "OT", "OT.bestlhoods")))
noise <- median(tapply(best$lnL, best$point, function(v) sd(sort(v, decreasing = TRUE)[1:min(5, length(v))])))
D <- DMULT * noise; top <- max(best$lnL)
lab <- function(p) ifelse(substr(p, 1, 1) == "U", "North America founding fixed", "Australia founding fixed")
best$profile <- lab(best$point); best$Tfix <- as.integer(sub(".*_T", "", best$point))
pmax_ <- aggregate(lnL ~ point + profile + Tfix, best, max)
pmax_$inside <- pmax_$lnL >= top - D
message(sprintf("noise %.0f lnL, cut %.0f below the best; points inside: %s", noise, D, paste(pmax_$point[pmax_$inside], collapse = " ")))

pA <- ggplot(best, aes(Tfix, top - lnL)) +
  geom_hline(yintercept = D, linetype = 2, colour = "#2171b5") +
  geom_jitter(width = 1.2, height = 0, size = 0.9, alpha = 0.5, colour = "grey40") +
  geom_line(data = pmax_, aes(Tfix, top - lnL), linewidth = 0.6) +
  geom_point(data = pmax_, aes(Tfix, top - lnL, shape = inside), size = 2) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "inside the cut", `FALSE` = "outside"), name = "best of the point") +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 10), breaks = c(0, 10, 50, 100, 500, 1000, 5000)) +
  facet_wrap(~profile, nrow = 1) +
  labs(x = "fixed founding time (generations before sampling)",
       y = "lnL below the global best\n(0 = best; dashed = envelope cut)") +
  theme_bw(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                  panel.grid.minor = element_blank(), legend.position = "bottom")

fb <- Sys.glob(file.path(base, pmax_$point[pmax_$inside], "run*", "OT", "OT.brent_lhoods"))
fr <- fsc2_read(fb); fr <- fr[is.finite(fr$lnL) & fr$NBA > 0 & fr$NBU > 0, ]
pm <- tapply(fr$lnL, fr$point, max)
fr <- fr[fr$lnL >= pm[fr$point] - D, ]
tr <- do.call(rbind, lapply(split(fr, fr$point), function(E) {
  if (nrow(E) > 500) E <- E[sample(nrow(E), 500), ]
  t <- fsc2_traj(E, gg); t$point <- E$point[1]; t
}))
tr$Tfix <- as.integer(sub(".*_T", "", tr$point)); tr$profile <- lab(tr$point)
bd <- aggregate(Ne ~ invader + point + Tfix + profile + g, tr, function(v) quantile(v, c(0.025, 0.5, 0.975)))
bd <- data.frame(bd[, 1:5], lo = bd$Ne[, 1], med = bd$Ne[, 2], hi = bd$Ne[, 3])
pB <- ggplot(bd, aes(g, ymin = lo, ymax = hi, fill = factor(Tfix))) +
  geom_ribbon(alpha = 0.35) + geom_line(aes(y = med, colour = factor(Tfix)), linewidth = 0.7) +
  scale_colour_viridis_d(option = "D", end = 0.85, name = "fixed founding time (gen)") +
  scale_fill_viridis_d(option = "D", end = 0.85, name = "fixed founding time (gen)") +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  facet_grid(profile ~ invader) +
  labs(x = "Generations before sampling", y = expression(N[e])) +
  theme_bw(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                  panel.grid.minor = element_blank(), legend.position = "bottom")
p <- patchwork::wrap_plots(pA, pB, ncol = 1, heights = c(1, 1.6))
for (ext in c("png", "pdf", "svg")) ggsave(file.path(out, paste0("FigS_fsc2_profile.", ext)), p, width = 7.5, height = 8.5, dpi = 300)
# linear Ne axis (free per panel): the log axis exaggerates the founder dip
# from generation 10: younger than that the NA exponential explodes to ~10^5-10^6 and flattens the axis
pBl <- pB %+% bd[bd$g >= 10, ]
pBl <- suppressMessages(pBl + scale_y_continuous(labels = scales::label_comma()) + facet_grid(profile ~ invader, scales = "free_y"))
pl <- patchwork::wrap_plots(pA, pBl, ncol = 1, heights = c(1, 1.6))
for (ext in c("png", "pdf", "svg")) ggsave(file.path(out, paste0("FigS_fsc2_profile_linear.", ext)), pl, width = 7.5, height = 8.5, dpi = 300)
print(pmax_[order(pmax_$profile, pmax_$Tfix), ], row.names = FALSE)
