# consensus_score.R  Objective agreement of GONE (LD) with the SFS methods, rate by rate (PLAN D19).
#
# For each GONE cM/Mb rate the trajectory is reduced to the common parameters:
#   T          bottleneck date (gone_calib.R sliding window, L = 11)
#   Ne_before  geometric mean of the 3 generations just older than T
#   Ne_after   geometric mean of the 3 lowest generations between gen 10 and T (the floor)
#   Ne_recent  geometric mean of generations 10-12 (GONE does not see younger than 1/(2 hc) = 10)
#   growth     slope of ln Ne on generation between gen 10 and the floor (backward rate,
#              the sign convention of fsc2's growth rate; ABC has steps, no growth)
# and scored against:
#   ABC   HPD level of the GONE value in the posterior (1 % of 50k sims): 0 = at the mode,
#         0.95 = on the edge of the 95 % HPD region, 1 = outside everything. Marginal per
#         parameter, and joint (Gaussian KDE on standardised T / log10 Ne) for every subset.
#   fsc2  inside / outside the interval spanned by the near-optimal runs of the founding-time
#         profile (lnL within 2 x the between-run Monte Carlo sd of the global maximum, all points
#         pooled). Not a calibrated confidence interval (composite likelihood, no bootstrap): it is
#         the region fsc2 cannot tell apart from its best fit. Count per subset = parameters inside.
# Three targets: Australia (Italy -> Australia), North America (Australia -> NA), and
# "North America, inherited" (the older Italy -> Australia bottleneck seen from NA:
# T = tiA, before = Italy, after = NbA, recent = NA's own).
#
# Inputs:  files/abc_joint_accepted_params.tsv (consensus_abc_joint.R), files/fsc2_profile/runs/,
#          04_demography/gone/files/calib_noX_dense/ (dates + Output_Ne_*)
# Outputs: files/consensus_score_{gone_features,abc_hpd,fsc2_intervals,fsc2_hits}.tsv
#          results/consensus_score.{pdf,png}, results/consensus_score_subsets.{pdf,png},
#          results/consensus_trajectories.{pdf,png}
#
#   Rscript 04_demography/consensus/scripts/consensus_score.R

source("project_tools/config.R")
source("04_demography/consensus/scripts/consensus_helpers.R")

FSC_DLNL <- 2   # multiplier of the measured between-run noise (see below), not a raw lnL cut
GDIR <- sub("calib_noX$", "calib_noX_dense", dir_gone_calib)
PARS <- c("T", "Ne_before", "Ne_after", "Ne_recent")

# ---- GONE features ------------------------------------------------------------
dts <- read.csv(file.path(GDIR, "gone_calib_dates.csv"))
dts <- dts[dts$L == params$gone_calib_L[1], ]
fs  <- list.files(GDIR, "^Output_Ne_(Australia|USA)_cM")
traj <- do.call(rbind, lapply(fs, function(f) {
  x <- read.table(file.path(GDIR, f), skip = 1, header = TRUE)
  data.frame(pop = sub("Output_Ne_(.*)_cM.*", "\\1", f), cMMb = as.numeric(sub(".*_cM", "", f)),
             g = x$Generation, Ne = x$Geometric_mean)
}))
gone <- do.call(rbind, lapply(seq_len(nrow(dts)), function(i) {
  d <- dts[i, ]; x <- traj[traj$pop == d$pop & abs(traj$cMMb - d$cMMb) < 1e-9, ]
  Tb <- d$gen_bottleneck
  win <- x[x$g >= 10 & x$g <= max(Tb, 12), ]
  low <- head(win[order(win$Ne), ], 3)
  gfl <- round(mean(low$g))
  gr  <- if (gfl >= 14) unname(coef(lm(log(Ne) ~ g, x[x$g >= 10 & x$g <= gfl, ]))[2]) else NA
  data.frame(invader = ifelse(d$pop == "USA", "North America", d$pop), cMMb = d$cMMb, T = Tb,
             Ne_before = gm(x$Ne[x$g > Tb & x$g <= Tb + 3]), Ne_after = gm(low$Ne),
             Ne_recent = gm(x$Ne[x$g >= 10 & x$g <= 12]), growth = gr, g_floor = gfl)
}))
gone <- gone[order(gone$invader, gone$cMMb), ]
gone$in_range <- gone$cMMb >= params$gone_cmmb_sens[1] & gone$cMMb <= params$gone_cmmb_sens[2]
write.table(gone, file.path(dir_consensus, "consensus_score_gone_features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- ABC features of the accepted sims ---------------------------------------
P <- read.delim(file.path(dir_consensus, "abc_joint_accepted_params.tsv"))
abc <- abc_features(P)

# ---- fsc2 near-optimal intervals ---------------------------------------------
fb <- Sys.glob(file.path(dir_consensus, "fsc2_profile", "runs", "*", "run*", "OT", "OT.bestlhoods"))
have_fsc <- length(fb) > 0
if (have_fsc) {
  fr <- fsc2_read(fb)
  fsc <- fsc2_features(fr)
  # Monte Carlo noise between runs of one point (sd of its top 5) is 20-110 lnL units, far above
  # any chi-square cut, so the cut is FSC_DLNL x the median of that noise across points
  noise <- median(tapply(fr$lnL, fr$point, function(v) sd(sort(v, decreasing = TRUE)[1:min(5, length(v))])))
  FSC_DLNL <- FSC_DLNL * noise
  near <- fr$lnL >= max(fr$lnL) - FSC_DLNL
  message(sprintf("fsc2: %d runs from %d points; %d within %g lnL of the best", nrow(fr), length(unique(fr$point)), sum(near), FSC_DLNL))
  fint <- do.call(rbind, lapply(names(fsc), function(k) {
    d <- fsc[[k]][near, ]; b <- fsc[[k]][which.max(fr$lnL), ]
    data.frame(target = k, param = names(d), best = unlist(b), lo = sapply(d, min), hi = sapply(d, max))
  }))
  write.table(fint, file.path(dir_consensus, "consensus_score_fsc2_intervals.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

targets <- names(abc)
subsets <- unlist(lapply(1:4, function(k) combn(PARS, k, simplify = FALSE)), recursive = FALSE)
hp <- list(); hits <- list()
for (k in targets) {
  g <- gone[gone$invader == sub(", inherited", "", k), ]
  for (S in subsets) {
    lab <- paste(S, collapse = "+")
    hp[[length(hp) + 1]] <- data.frame(target = k, cMMb = g$cMMb, in_range = g$in_range, subset = lab,
                                       n_par = length(S), hpd = hpd_level(abc[[k]][, S, drop = FALSE], g[, S, drop = FALSE]))
    if (have_fsc) {
      fi <- fint[fint$target == k, ]
      inside <- sapply(S, function(p) g[[p]] >= fi$lo[fi$param == p] & g[[p]] <= fi$hi[fi$param == p])
      hits[[length(hits) + 1]] <- data.frame(target = k, cMMb = g$cMMb, in_range = g$in_range, subset = lab,
                                             n_par = length(S), n_in = rowSums(matrix(inside, nrow = nrow(g))))
    }
  }
  if (have_fsc && k != "North America, inherited") {
    fi <- fint[fint$target == k & fint$param == "growth", ]
    hits[[length(hits) + 1]] <- data.frame(target = k, cMMb = g$cMMb, in_range = g$in_range, subset = "growth",
                                           n_par = 1, n_in = as.integer(!is.na(g$growth) & g$growth >= fi$lo & g$growth <= fi$hi))
  }
}
hp <- do.call(rbind, hp); write.table(hp, file.path(dir_consensus, "consensus_score_abc_hpd.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (have_fsc) { hits <- do.call(rbind, hits); write.table(hits, file.path(dir_consensus, "consensus_score_fsc2_hits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE) }

# ---- figure 1: per target, marginal + joint ABC lines, fsc2 hits as tiles -----
rng <- params$gone_cmmb_core; canon <- params$gone_cmmb_canon
# tables keep every rate; figures show only the core range
inc <- function(x) x >= rng[1] - 1e-9 & x <= rng[2] + 1e-9
hp <- hp[inc(hp$cMMb), ]; if (have_fsc) hits <- hits[inc(hits$cMMb), ]
plab <- c(T = "T", Ne_before = "Ne before", Ne_after = "Ne after (floor)", Ne_recent = "Ne recent (gen 10-12)")
hm <- hp[hp$n_par == 1 | hp$n_par == 4, ]
hm$curve <- ifelse(hm$n_par == 4, "joint (all 4)", plab[hm$subset])
hm$curve <- factor(hm$curve, c(plab, "joint (all 4)"))
pA <- ggplot(hm, aes(cMMb, hpd, colour = curve, linewidth = curve == "joint (all 4)")) +
  annotate("rect", xmin = rng[1], xmax = rng[2], ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_hline(yintercept = 0.95, linetype = 2) + geom_vline(xintercept = canon, colour = "red", linewidth = 0.3) +
  geom_line() + geom_point(size = 0.8) + facet_wrap(~target, nrow = 1) +
  scale_colour_manual(values = c(setNames(c("#1b9e77", "#d95f02", "#7570b3", "#e7298a"), plab), `joint (all 4)` = "black"), name = NULL) +
  scale_linewidth_manual(values = c(`FALSE` = 0.4, `TRUE` = 1.1), guide = "none") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "ABC HPD level of the GONE value\n(0 = mode, > 0.95 = outside)") + theme_bw(base_size = 9)
plots <- list(pA)
if (have_fsc) {
  ht <- hits[hits$n_par == 1, ]
  ht$param <- factor(ifelse(ht$subset == "growth", "growth", plab[ht$subset]), c(plab, "growth"))
  tot <- aggregate(n_in ~ target + cMMb, hits[hits$subset %in% c(PARS, "growth"), ], sum)
  pB <- ggplot(ht, aes(cMMb, param, fill = factor(n_in))) +
    geom_tile(colour = "white", height = 0.9) +
    geom_text(data = tot, aes(cMMb, 0.3, label = n_in), inherit.aes = FALSE, size = 2) +
    geom_vline(xintercept = canon, colour = "red", linewidth = 0.3) +
    geom_vline(xintercept = rng, linetype = 3) +
    scale_fill_manual(values = c(`0` = "grey85", `1` = "#2c7fb8"), labels = c("outside", "inside"), name = "fsc2 interval") +
    facet_wrap(~target, nrow = 1) +
    labs(x = "GONE recombination rate (cM/Mb)", y = NULL,
         caption = sprintf("fsc2: runs within %.0f lnL (2 x between-run noise) of the best (%d runs, %d profile points so far); numbers = parameters inside",
                           FSC_DLNL, sum(near), length(unique(fr$point)))) +
    theme_bw(base_size = 9)
  plots <- list(pA, pB)
}
p <- patchwork::wrap_plots(plots, ncol = 1, heights = c(1.3, 1)) +
  patchwork::plot_annotation(title = "GONE vs SFS methods, rate by rate",
                             subtitle = "grey band / dotted = core range 2.0-3.7 cM/Mb (Tribolium and Dendroctonus transferred); red = 3.25")
ggsave(file.path(dir_consensus_res, "consensus_score.pdf"), p, width = 12, height = 6.5)
ggsave(file.path(dir_consensus_res, "consensus_score.png"), p, width = 12, height = 6.5, dpi = 200)

# ---- figure 2: every subset of parameters (ABC joint HPD; fsc2 count) ---------
hp$subset <- factor(hp$subset, unique(hp$subset[order(hp$n_par)]))
p2 <- ggplot(hp, aes(cMMb, subset, fill = hpd)) + geom_tile() +
  { if (have_fsc) geom_text(data = transform(hits[hits$subset != "growth", ], subset = factor(subset, levels(hp$subset))),
                            aes(cMMb, subset, label = n_in), inherit.aes = FALSE, size = 1.8, colour = "white") } +
  geom_vline(xintercept = canon, colour = "red", linewidth = 0.3) + geom_vline(xintercept = rng, linetype = 3) +
  scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 1), name = "ABC HPD level") +
  facet_wrap(~target, nrow = 1) +
  labs(x = "GONE recombination rate (cM/Mb)", y = NULL, title = "ABC joint HPD level per parameter subset (fill); fsc2 parameters inside the interval (numbers)") +
  theme_bw(base_size = 8)
ggsave(file.path(dir_consensus_res, "consensus_score_subsets.pdf"), p2, width = 13, height = 5.5)
ggsave(file.path(dir_consensus_res, "consensus_score_subsets.png"), p2, width = 13, height = 5.5, dpi = 200)

# ---- figure 3: trajectories, ABC 95 % region (bands) + fsc2 near-optimal + GONE per rate ----
gg <- 1:200
in95 <- lapply(abc[c("Australia", "North America")], function(A) hpd_level(A[, PARS], A[, PARS]) < 0.95)
ta <- abc_traj(P, gg)
ta <- ta[unlist(lapply(c("Australia", "North America"), function(k) rep(in95[[k]], each = length(gg)))), ]
band <- do.call(rbind, lapply(split(ta, list(ta$invader, ta$g)), function(d) {
  q <- quantile(d$Ne, c(0.025, 0.25, 0.5, 0.75, 0.975))
  data.frame(invader = d$invader[1], g = d$g[1], lo = q[1], q1 = q[2], med = q[3], q3 = q[4], hi = q[5])
}))
write.table(band, file.path(dir_consensus, "consensus_abc_traj_band.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gt <- traj; gt$invader <- ifelse(gt$pop == "USA", "North America", gt$pop)
gt <- gt[gt$cMMb >= rng[1] & gt$cMMb <= rng[2] & gt$g >= 10 & gt$g <= max(gg), ]
# Australian demes (GONE per deme, noX_no5, 2.0-3.7 by 0.1; job 300450) get their own facets, with the
# same ABC band and fsc2 fits as pooled Australia (both model Australia as one deme)
SDIR <- file.path(dirname(GDIR), "subpops_noX_no5_dense")
dm <- do.call(rbind, lapply(list.files(SDIR, "^Output_Ne_Australia_.*_cM"), function(f) {
  x <- read.table(file.path(SDIR, f), skip = 1, header = TRUE)
  data.frame(pop = sub("Output_Ne_(.*)_cM.*", "\\1", f), cMMb = as.numeric(sub(".*_cM", "", f)),
             g = x$Generation, Ne = x$Geometric_mean)
}))
dm <- dm[dm$cMMb >= rng[1] - 1e-9 & dm$cMMb <= rng[2] + 1e-9 & dm$g >= 10 & dm$g <= max(gg), ]
FAC <- c("Australia", "Australia East (no chr5)", "Australia West + Canberra (no chr5)", "North America")
dm$invader <- ifelse(grepl("East", dm$pop), FAC[2], FAC[3])
gt <- rbind(gt[, c("invader", "cMMb", "g", "Ne")], dm[, c("invader", "cMMb", "g", "Ne")])
dup_aus <- function(d) { a <- d[d$invader == "Australia", ]
  f <- rbind(d, transform(a, invader = FAC[2]), transform(a, invader = FAC[3])); f$invader <- factor(f$invader, FAC); f }
gt$invader <- factor(gt$invader, FAC); band <- dup_aus(band)
ftr <- if (have_fsc) dup_aus(fsc2_traj(fr[near, ], gg)) else NULL
# per-deme ABC / fsc2 fits (consensus_demes.R) replace the repeated pooled ones where they exist
own <- c()
for (k in 2:3) {
  deme <- c("", "Australia_East", "Australia_WestCanberra")[k]
  fb_ <- file.path(dir_consensus, "abc_demes", paste0("abc_traj_band_", deme, ".tsv"))
  if (file.exists(fb_)) {
    band <- rbind(band[band$invader != FAC[k], ], data.frame(invader = factor(FAC[k], FAC), read.delim(fb_)))
    own <- c(own, paste(sub("Australia_", "", deme), "ABC"))
  }
  ff_ <- file.path(dir_consensus, "fsc2_demes", paste0("fsc2_near_", deme, ".tsv"))
  if (have_fsc && file.exists(ff_)) {
    f <- read.delim(ff_); f <- f[f$near, ]
    t_ <- fsc2_traj(f, gg); t_ <- t_[t_$invader == "Australia", ]; t_$invader <- factor(FAC[k], FAC); t_$id <- -t_$id
    ftr <- rbind(ftr[ftr$invader != FAC[k], ], t_[, names(ftr)])
    own <- c(own, paste(sub("Australia_", "", deme), "fsc2"))
  }
}
deme_sub <- if (length(own)) paste0("own fits in the deme facets: ", paste(own, collapse = ", "), "; the rest repeat pooled Australia") else
  "ABC and fsc2 are the pooled-Australia fits, repeated"
p3 <- ggplot() +
  geom_ribbon(data = band, aes(g, ymin = lo, ymax = hi), fill = "grey70", alpha = 0.5) +
  geom_ribbon(data = band, aes(g, ymin = q1, ymax = q3), fill = "grey45", alpha = 0.5) +
  geom_line(data = band, aes(g, med), colour = "grey20", linetype = 2) +
  geom_line(data = gt, aes(g, Ne, group = cMMb, colour = cMMb), linewidth = 0.3, alpha = 0.7) +
  geom_line(data = gt[abs(gt$cMMb - canon) < 1e-9, ], aes(g, Ne), colour = "black", linewidth = 0.9) +
  { if (have_fsc) geom_line(data = ftr, aes(g, Ne, group = id), colour = "#08519c", linewidth = 0.6) } +
  scale_colour_viridis_c(option = "H", name = "GONE cM/Mb") +
  scale_y_log10() + facet_wrap(~invader, ncol = 2) +
  labs(x = "generations before sampling", y = "Ne (diploid)",
       title = "Ne trajectories: ABC (grey bands = 50 / 95 % of the sims inside the joint 95 % HPD; dashed = median), fsc2 near-optimal fits (blue), GONE 2.0-3.7 cM/Mb (black solid = 3.25)",
       subtitle = paste0("Australian deme facets: GONE per deme (no chr5 / chr8, 2.0-3.7 by 0.1); ", deme_sub)) +
  theme_bw(base_size = 9)
ggsave(file.path(dir_consensus_res, "consensus_trajectories.pdf"), p3, width = 12, height = 8)
ggsave(file.path(dir_consensus_res, "consensus_trajectories.png"), p3, width = 12, height = 8, dpi = 200)
# same on a linear Ne axis (free per invader; the scale replaces the log one)
p3l <- suppressMessages(p3 + scale_y_continuous(labels = scales::label_comma()) + facet_wrap(~invader, ncol = 2, scales = "free_y"))
ggsave(file.path(dir_consensus_res, "consensus_trajectories_linear.pdf"), p3l, width = 12, height = 8)
ggsave(file.path(dir_consensus_res, "consensus_trajectories_linear.png"), p3l, width = 12, height = 8, dpi = 200)
# linear, cut at 150k: GONE's old millions flatten everything else otherwise
p3z <- suppressMessages(p3 + scale_y_continuous(labels = scales::label_comma()) + coord_cartesian(ylim = c(0, 1.5e5)))
ggsave(file.path(dir_consensus_res, "consensus_trajectories_linear_zoom.pdf"), p3z, width = 12, height = 8)
ggsave(file.path(dir_consensus_res, "consensus_trajectories_linear_zoom.png"), p3z, width = 12, height = 8, dpi = 200)
print(hp[hp$n_par == 4 & abs(hp$cMMb - canon) < 1e-9, ])
if (have_fsc) print(fint, digits = 3)

# ---- interactive versions (plotly): tooltips on GONE, ABC and fsc2 curves --------
gt$tip <- sprintf("GONE %.3f cM/Mb<br>gen %d<br>Ne %s", gt$cMMb, gt$g, format(round(gt$Ne), big.mark = ","))
band$tip <- sprintf("ABC (joint 95 %%)<br>gen %d<br>median %s<br>50 %%: %s-%s<br>95 %%: %s-%s", band$g,
                    format(round(band$med), big.mark = ","), format(round(band$q1), big.mark = ","), format(round(band$q3), big.mark = ","),
                    format(round(band$lo), big.mark = ","), format(round(band$hi), big.mark = ","))
pi <- ggplot() +
  geom_ribbon(data = band, aes(g, ymin = lo, ymax = hi), fill = "grey70", alpha = 0.5) +
  geom_ribbon(data = band, aes(g, ymin = q1, ymax = q3), fill = "grey45", alpha = 0.5) +
  geom_line(data = band, aes(g, med, text = tip, group = 1), colour = "grey20", linetype = 2) +
  geom_line(data = gt, aes(g, Ne, group = cMMb, colour = cMMb, text = tip), linewidth = 0.4)
if (have_fsc) {
  ft <- ftr
  ft$tip <- sprintf("fsc2 run %d (near-optimal)<br>gen %d<br>Ne %s", ft$id, ft$g, format(round(ft$Ne), big.mark = ","))
  pi <- pi + geom_line(data = ft, aes(g, Ne, group = id, text = tip), colour = "#08519c", linewidth = 0.6)
}
pi <- pi + scale_colour_viridis_c(option = "H", name = "GONE cM/Mb") + facet_wrap(~invader, ncol = 2) +
  labs(x = "generations before sampling", y = "Ne (diploid)") + theme_bw(base_size = 9)
save_widget <- function(p, stem) {   # no pandoc here: not self-contained, JS in a sibling lib folder
  w <- plotly::ggplotly(p, tooltip = "text")
  htmlwidgets::saveWidget(w, file.path(normalizePath(dir_consensus_res), paste0(stem, ".html")),
                          selfcontained = FALSE, libdir = "plotly_lib", title = stem)
}
save_widget(pi + scale_y_log10(), "consensus_trajectories_interactive_log")
save_widget(pi + scale_y_continuous(labels = scales::label_comma()) + coord_cartesian(ylim = c(0, 1.5e5)),
            "consensus_trajectories_interactive_linear_zoom")
