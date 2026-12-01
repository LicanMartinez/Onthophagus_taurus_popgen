# consensus_fsc2_envelope.R  fsc2 likelihood envelopes vs the ABC joint posterior (PLAN D19, phase 2c).
#
# fsc2 gives no posterior, but every ECM run logs the parameter vectors it visited with their
# ln L (OT.brent_lhoods, ~244 per run; 23 points x 20 runs ~ 110k vectors). The envelope at
# level D = the vectors with ln L >= max - D. D is a multiple (1, 2, 4) of the between-run Monte
# Carlo sd of the best runs (20-110 ln L units at -n 1e5), not a chi-square cut: composite
# likelihood, no bootstrap calibration (too costly), so the reading is "is the overlap stable
# across D", not a nominal coverage.
# Overlap with ABC (accepted sims inside the joint 95 % HPD), per target and parameter subset:
#   abc_in_fsc   fraction of the ABC region inside the fsc2 envelope
#   fsc_in_abc   fraction of the envelope inside the ABC 95 % HPD region
# A point is "inside the envelope" when its nearest envelope vector (standardised axes) is no
# farther than the 95th percentile of nearest-neighbour distances within the envelope.
# Falls back to OT.bestlhoods (one vector per run) while the brent logs are not fetched.
#
# Inputs:  files/fsc2_profile/runs/<point>/run<NN>/OT/OT.brent_lhoods (or .bestlhoods),
#          files/abc_joint_accepted_params.tsv
# Outputs: files/consensus_fsc2_envelope_overlap.tsv, results/consensus_fsc2_envelope.{pdf,png},
#          results/consensus_trajectories_envelope.{pdf,png}
#
#   Rscript 04_demography/consensus/scripts/consensus_fsc2_envelope.R

source("project_tools/config.R")
source("04_demography/consensus/scripts/consensus_helpers.R")

DMULT <- c(1, 2, 4)
PARS  <- c("T", "Ne_before", "Ne_after", "Ne_recent")
base  <- file.path(dir_consensus, "fsc2_profile", "runs")

best <- fsc2_read(Sys.glob(file.path(base, "*", "run*", "OT", "OT.bestlhoods")))
noise <- median(tapply(best$lnL, best$point, function(v) sd(sort(v, decreasing = TRUE)[1:min(5, length(v))])))
fb <- Sys.glob(file.path(base, "*", "run*", "OT", "OT.brent_lhoods"))
src <- if (length(fb)) "brent_lhoods" else "bestlhoods"
fr <- if (length(fb)) fsc2_read(fb) else best
fr <- fr[is.finite(fr$lnL) & fr$NBA > 0 & fr$NBU > 0, ]
message(sprintf("%s: %d vectors, %d points; between-run noise %.0f lnL", src, nrow(fr), length(unique(fr$point)), noise))

P <- read.delim(file.path(dir_consensus, "abc_joint_accepted_params.tsv"))
abc <- abc_features(P); fsc <- fsc2_features(fr)
subsets <- unlist(lapply(1:4, function(k) combn(PARS, k, simplify = FALSE)), recursive = FALSE)

inside_cloud <- function(cloud, pts) {     # nearest-neighbour membership on standardised axes
  X <- tf_axes(cloud); Y <- tf_axes(pts); mu <- colMeans(X); s <- apply(X, 2, sd); s[!is.finite(s) | s == 0] <- 1
  X <- scale(X, mu, s); Y <- scale(Y, mu, s)
  nn <- function(Z, self) apply(Z, 1, function(z) { d <- sqrt(colSums((t(X) - z)^2)); if (self) d[d == 0] <- Inf; min(d) })
  thr <- if (nrow(X) > 1) quantile(nn(X, TRUE), 0.95) else 0
  nn(Y, FALSE) <= thr
}

ov <- list(); env_pts <- list()
for (k in names(abc)) {
  A <- abc[[k]]; a95 <- hpd_level(A[, PARS], A[, PARS]) < 0.95
  for (m in DMULT) {
    keep <- fr$lnL >= max(fr$lnL) - m * noise
    E <- fsc[[k]][keep, PARS]
    env_pts[[length(env_pts) + 1]] <- cbind(target = k, D = paste0(m, "x"), E)
    for (S in subsets) {
      ov[[length(ov) + 1]] <- data.frame(target = k, D = paste0(m, "x"), D_lnL = m * noise, n_env = nrow(E),
        subset = paste(S, collapse = "+"), n_par = length(S),
        abc_in_fsc = mean(inside_cloud(E[, S, drop = FALSE], A[a95, S, drop = FALSE])),
        fsc_in_abc = mean(hpd_level(A[a95, S, drop = FALSE], E[, S, drop = FALSE]) < 0.95))
    }
  }
}
ov <- do.call(rbind, ov); env_pts <- do.call(rbind, env_pts)
write.table(ov, file.path(dir_consensus, "consensus_fsc2_envelope_overlap.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(ov[ov$n_par %in% c(1, 4), c("target", "D", "n_env", "subset", "abc_in_fsc", "fsc_in_abc")], digits = 2)

# ---- figure: overlap per subset and D; T x Ne_after with both regions ---------
ov$subset <- factor(ov$subset, unique(ov$subset[order(ov$n_par)]))
lo <- tidyr::pivot_longer(ov, c(abc_in_fsc, fsc_in_abc), names_to = "direction")
lo$direction <- c(abc_in_fsc = "ABC region inside fsc2 envelope", fsc_in_abc = "fsc2 envelope inside ABC 95 % HPD")[lo$direction]
pA <- ggplot(lo, aes(D, subset, fill = value)) + geom_tile() + geom_text(aes(label = sprintf("%.2f", value)), size = 1.8) +
  scale_fill_viridis_c(limits = c(0, 1), name = "fraction") + facet_grid(direction ~ target) +
  labs(x = "envelope level (x between-run noise)", y = NULL) + theme_bw(base_size = 8)
a2 <- do.call(rbind, lapply(names(abc), function(k) cbind(target = k, abc[[k]][, PARS])))
pB <- ggplot() +
  geom_density_2d(data = a2, aes(T, Ne_after), colour = "black", linewidth = 0.3, bins = 5) +
  geom_point(data = env_pts, aes(T, Ne_after, colour = D), size = 0.6, alpha = 0.6) +
  scale_colour_manual(values = c(`4x` = "#c6dbef", `2x` = "#6baed6", `1x` = "#08519c"), name = "fsc2 envelope") +
  scale_y_log10() + facet_wrap(~target, nrow = 1) +
  labs(x = "founding time (gen)", y = "Ne after founding") + theme_bw(base_size = 8)
p <- patchwork::wrap_plots(pA, pB, ncol = 1, heights = c(2, 1)) +
  patchwork::plot_annotation(title = sprintf("fsc2 likelihood envelopes vs ABC joint posterior (%s, %d vectors)", src, nrow(fr)))
ggsave(file.path(dir_consensus_res, "consensus_fsc2_envelope.pdf"), p, width = 12, height = 10)
ggsave(file.path(dir_consensus_res, "consensus_fsc2_envelope.png"), p, width = 12, height = 10, dpi = 200)

# ---- trajectories: ABC band, fsc2 envelope band (2x), their intersection, GONE -------
gg <- 1:200
keep2 <- fr$lnL >= max(fr$lnL) - 2 * noise
ft <- fsc2_traj(fr[keep2, ], gg)
qband <- function(d) do.call(rbind, lapply(split(d, list(d$invader, d$g), drop = TRUE), function(x)
  data.frame(invader = x$invader[1], g = x$g[1], lo = quantile(x$Ne, 0.025), hi = quantile(x$Ne, 0.975))))
fband <- qband(ft)
aband <- read.delim(file.path(dir_consensus, "consensus_abc_traj_band.tsv"))
# intersection: ABC sims (joint 95 %) that also fall inside the fsc2 2x envelope (all 4 parameters)
ix <- lapply(c("Australia", "North America"), function(k) {
  A <- abc[[k]]; a95 <- hpd_level(A[, PARS], A[, PARS]) < 0.95
  a95 & inside_cloud(fsc[[k]][keep2, PARS], A[, PARS])
}); names(ix) <- c("Australia", "North America")
it <- abc_traj(P, gg)
it <- it[unlist(lapply(names(ix), function(k) rep(ix[[k]], each = length(gg)))), ]
iband <- if (nrow(it)) qband(it) else NULL
gdir <- sub("calib_noX$", "calib_noX_dense", dir_gone_calib)
gt <- do.call(rbind, lapply(list.files(gdir, "^Output_Ne_(Australia|USA)_cM"), function(f) {
  x <- read.table(file.path(gdir, f), skip = 1, header = TRUE)
  data.frame(invader = ifelse(grepl("USA", f), "North America", "Australia"), cMMb = as.numeric(sub(".*_cM", "", f)),
             g = x$Generation, Ne = x$Geometric_mean)
}))
gt <- gt[gt$cMMb >= params$gone_cmmb_core[1] - 1e-9 & gt$cMMb <= params$gone_cmmb_core[2] + 1e-9 & gt$g >= 10 & gt$g <= max(gg), ]
p3 <- ggplot() +
  geom_ribbon(data = aband, aes(g, ymin = lo, ymax = hi), fill = "grey60", alpha = 0.4) +
  geom_ribbon(data = fband, aes(g, ymin = lo, ymax = hi), fill = "#6baed6", alpha = 0.4) +
  { if (!is.null(iband)) geom_ribbon(data = iband, aes(g, ymin = lo, ymax = hi), fill = NA, colour = "darkgreen", linewidth = 0.6) } +
  geom_line(data = gt, aes(g, Ne, group = cMMb, colour = cMMb), linewidth = 0.3, alpha = 0.7) +
  geom_line(data = gt[abs(gt$cMMb - params$gone_cmmb_canon) < 1e-9, ], aes(g, Ne), colour = "black", linewidth = 0.9) +
  scale_colour_viridis_c(option = "H", name = "GONE cM/Mb") + scale_y_log10() + facet_wrap(~invader) +
  labs(x = "generations before sampling", y = "Ne (diploid)",
       title = "grey = ABC joint 95 %; blue = fsc2 envelope (2x noise); green outline = ABC sims inside both; lines = GONE 2.0-3.7 (black 3.25)") +
  theme_bw(base_size = 9)
ggsave(file.path(dir_consensus_res, "consensus_trajectories_envelope.pdf"), p3, width = 12, height = 4.8)
ggsave(file.path(dir_consensus_res, "consensus_trajectories_envelope.png"), p3, width = 12, height = 4.8, dpi = 200)
