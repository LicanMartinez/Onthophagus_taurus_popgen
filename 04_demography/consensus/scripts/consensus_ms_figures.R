# consensus_ms_figures.R  Manuscript figures of the consensus demography (PLAN D19, 2026-10-28).
#
# Regenerates from whatever fsc2 / ABC / GONE outputs are present, so it is simply re-run when the
# final fsc2 envelopes arrive. No titles: captions live in the manuscript md.
#   Fig 4   {#fig:gone}             Australia (pooled) and North America: ABC band (50 / 95 % of the
#                                   accepted sims inside the joint 95 % HPD, dashed median), fsc2
#                                   likelihood envelope (2.5-97.5 % of the trajectories of every ECM vector
#                                   within D x between-run noise of the best), GONE 2.0-3.7 cM/Mb (highlighted rate black)
#   Fig S   {#fig:gone-demes}       same for Australia East and West + Canberra (no chr5 / chr8), each with its own
#                                   ABC (consensus_demes.R) and fsc2 free-estimation envelope (fsc2_demes runs); OT_DEMES_FITS=0 = GONE only
#   Fig S   {#fig:consensus-score}  GONE feature per rate (T, Ne before, Ne after, Ne recent) against the ABC
#                                   95 % interval and the fsc2 envelope range; filled = inside both
# Numbers for the text: files/consensus_ms_numbers.tsv
#
# Environment:
#   OT_GONE_RATE    highlighted GONE rate (default 2.25); deme runs are on a 0.1 grid, so the nearest rates are drawn
#   OT_GONE_ALL=1   also draw every other rate of 2.0-3.7 (coloured)
#   OT_FSC2_DMULT   envelope level, multiple of the between-run noise (default 2)
#   OT_MS_COPY=1    also copy the figures to manuscript/Resubmission/assets/figures (only once stable)
#
# Inputs:  files/abc_joint_accepted_params.tsv, files/abc_demes/{abc_accepted,abc_traj_band}_<deme>.tsv,
#          files/fsc2_profile/runs/*/run*/OT/OT.{brent_lhoods,bestlhoods}, files/fsc2_demes/runs/<deme>/...,
#          04_demography/gone/files/{calib_noX_dense, subpops_noX_no5_dense}/Output_Ne_*,
#          files/consensus_score_gone_features.tsv (consensus_score.R)
# Outputs: results/ms/Fig4_demography_consensus, FigS_gone_demes, FigS_consensus_score, FigS_consensus_coverage (.png .svg .pdf);
#          *_linear: same trajectories on a linear Ne axis from generation 10
#
#   Rscript 04_demography/consensus/scripts/consensus_ms_figures.R

source("project_tools/config.R")
source("04_demography/consensus/scripts/consensus_helpers.R")

# 2.625: best consensus in FigS_consensus_coverage (2026-10-28, Lican): maximum NA coverage by the fsc2 envelope
# (50 %) with ~73 % inside ABC's 95 % band. RATE2 (dashed) = the rate whose NA trajectory sits best in ABC (2.875,
# 100 %). Both provisional until the fsc2 profile is complete; params$gone_cmmb_canon (3.25) is still the canonical
# rate elsewhere until PLAN D19 says otherwise
RATE  <- as.numeric(Sys.getenv("OT_GONE_RATE", "2.625"))
RATE2 <- as.numeric(Sys.getenv("OT_GONE_RATE2", "2.875"))
ALL_RATES <- Sys.getenv("OT_GONE_ALL") == "1"   # 1 = draw every rate of the core range, not only the highlighted one
DMULT <- as.numeric(Sys.getenv("OT_FSC2_DMULT", "2"))
rng   <- params$gone_cmmb_core
PARS  <- c("T", "Ne_before", "Ne_after", "Ne_recent")
GEN_YEARS <- 2020 - 1971            # North America: first record 1971, sampled ~2020
gg  <- 1:200
out <- file.path(dir_consensus_res, "ms"); dir.create(out, FALSE, TRUE)
gdir <- "04_demography/gone/files"
set.seed(1)

save3 <- function(p, name, w, h) {
  for (ext in c("png", "pdf", "svg")) ggsave(file.path(out, paste0(name, ".", ext)), p, width = w, height = h, dpi = 300)
  if (Sys.getenv("OT_MS_COPY") == "1")
    file.copy(file.path(out, paste0(name, ".", c("png", "pdf", "svg"))), "manuscript/Resubmission/assets/figures", overwrite = TRUE)
}
qband <- function(d) do.call(rbind, lapply(split(d, list(d$panel, d$g), drop = TRUE), function(x) {
  q <- quantile(x$Ne, c(0.025, 0.25, 0.5, 0.75, 0.975))
  data.frame(panel = x$panel[1], g = x$g[1], lo = q[1], q1 = q[2], med = q[3], q3 = q[4], hi = q[5])
}))

# ---- fsc2 envelopes: every ECM vector within DMULT x between-run noise of the best ----------
envelope <- function(runs_glob) {
  best <- fsc2_read(Sys.glob(file.path(runs_glob, "OT", "OT.bestlhoods")))
  # noise = sd of the top 5 runs (per profile point when there are points, pooled otherwise)
  noise <- median(tapply(best$lnL, best$point, function(v) sd(sort(v, decreasing = TRUE)[1:min(5, length(v))])))
  fb <- Sys.glob(file.path(runs_glob, "OT", "OT.brent_lhoods"))
  fr <- if (length(fb)) fsc2_read(fb) else best
  fr <- fr[is.finite(fr$lnL) & fr$NBA > 0 & fr$NBU > 0, ]
  E <- fr[fr$lnL >= max(fr$lnL) - DMULT * noise, ]
  message(sprintf("fsc2 %s: %d vectors (%s), %d in the envelope (%.0f lnL = %g x noise)",
                  runs_glob, nrow(fr), if (length(fb)) "brent" else "best", nrow(E), DMULT * noise, DMULT))
  attr(E, "all") <- fr
  E
}
ftraj <- function(E, inv, panel) {
  if (nrow(E) > 1500) E <- E[sample(nrow(E), 1500), ]
  t <- fsc2_traj(E, gg); t <- t[t$invader == inv, ]; t$panel <- panel; t
}
Epool <- envelope(file.path(dir_consensus, "fsc2_profile", "runs", "*", "run*"))
DEMES <- c(Australia_East = "Australia East", Australia_WestCanberra = "Australia West + Canberra")
Edeme <- lapply(names(DEMES), function(d) envelope(file.path(dir_consensus, "fsc2_demes", "runs", d, "run*")))
names(Edeme) <- names(DEMES)

# ---- ABC bands ------------------------------------------------------------------
P <- read.delim(file.path(dir_consensus, "abc_joint_accepted_params.tsv"))
abc <- abc_features(P)
in95 <- function(A) hpd_level(A[, PARS], A[, PARS]) < 0.95
abc_band <- function(P, inv, panel) {
  A <- abc_features(P)[[inv]]
  t <- abc_traj(P, gg); t <- t[t$invader == inv, ]
  t <- t[rep(in95(A), each = length(gg)), ]; t$panel <- panel; qband(t)
}

# ---- GONE -----------------------------------------------------------------------
read_gone <- function(dir, pat, panel) {
  fs <- list.files(file.path(gdir, dir), sprintf("^Output_Ne_%s_cM[0-9.]+$", pat), full.names = TRUE)
  d <- do.call(rbind, lapply(fs, function(f) {
    x <- read.table(f, skip = 1, header = TRUE)
    data.frame(panel = panel, cMMb = round(as.numeric(sub(".*_cM", "", f)), 3), g = x$Generation, Ne = x$Geometric_mean)
  }))
  d[d$cMMb >= rng[1] - 1e-9 & d$cMMb <= rng[2] + 1e-9 & d$g >= 10 & d$g <= max(gg), ]
}

traj_plot <- function(band, fb, gone, lv) {
  band$panel <- factor(band$panel, lv); fb$panel <- factor(fb$panel, lv); gone$panel <- factor(gone$panel, lv)
  pick <- function(r, lab) { d <- abs(gone$cMMb - r); x <- gone[d <= min(d) + 1e-6, ]
    if (nrow(x)) x$which <- sprintf("GONE %s cM/Mb (%s)", paste(sort(unique(x$cMMb)), collapse = " / "), lab); x }
  hl <- rbind(pick(RATE, "consensus"), pick(RATE2, "best fit to ABC"))
  hl$which <- factor(hl$which, unique(hl$which))
  if (!ALL_RATES) gone <- gone[0, ]
  ggplot() +
    geom_ribbon(data = band, aes(g, ymin = lo, ymax = hi, fill = "ABC 95 %")) +
    geom_ribbon(data = band, aes(g, ymin = q1, ymax = q3, fill = "ABC 50 %")) +
    geom_ribbon(data = fb, aes(g, ymin = lo, ymax = hi, fill = "fsc2 envelope"), alpha = 0.45) +
    geom_line(data = band, aes(g, med), colour = "grey15", linetype = 2, linewidth = 0.4) +
    geom_line(data = gone, aes(g, Ne, group = cMMb, colour = cMMb), linewidth = 0.3, alpha = 0.8) +
    geom_line(data = hl, aes(g, Ne, group = cMMb, linetype = which), colour = "black", linewidth = 0.7) +
    scale_fill_manual(values = c(`ABC 95 %` = "grey82", `ABC 50 %` = "grey62", `fsc2 envelope` = "#4292c6"), name = NULL) +
    { if (ALL_RATES) scale_colour_viridis_c(option = "H", name = sprintf("GONE cM/Mb\n(black = %g)", RATE), limits = rng) } +
    scale_linetype_manual(values = setNames(c(1, 2), levels(hl$which)), name = NULL) +
    scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    facet_wrap(~panel, nrow = 1) +
    labs(x = "Generations before sampling", y = expression(N[e])) +
    theme_bw(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
                                    panel.grid.minor = element_blank(), legend.key.height = unit(0.4, "cm"))
}

# ---- Fig 4: pooled Australia + North America -------------------------------------
lv4 <- c("Australia", "North America")
b4 <- rbind(abc_band(P, "Australia", lv4[1]), abc_band(P, "North America", lv4[2]))
f4 <- qband(rbind(ftraj(Epool, "Australia", lv4[1]), ftraj(Epool, "North America", lv4[2])))
g4 <- rbind(read_gone("calib_noX_dense", "Australia", lv4[1]), read_gone("calib_noX_dense", "USA", lv4[2]))
# Fig4_demography_consensus itself is drawn by consensus_fig4.R (canonical style, 2026-10-29); the bands here feed the linear version
# linear Ne from generation 10 (younger, fsc2's NA exponential explodes to 10^5-10^6 and flattens the axis); free y per panel
lin10 <- function(b, f, g, lv) suppressMessages(traj_plot(b[b$g >= 10, ], f[f$g >= 10, ], g[g$g >= 10, ], lv) +
  scale_y_continuous(labels = scales::label_comma()) + facet_wrap(~panel, nrow = 1, scales = "free_y"))
save3(lin10(b4, f4, g4, lv4), "Fig4_demography_consensus_linear", 7.5, 3.4)

# ---- Fig S: Australian demes, each with its own ABC and fsc2 ---------------------
lvd <- unname(DEMES)
gd <- do.call(rbind, lapply(names(DEMES), function(d) read_gone("subpops_noX_no5_dense", d, DEMES[[d]])))
if (Sys.getenv("OT_DEMES_FITS", "1") == "1") {
  bd <- do.call(rbind, lapply(names(DEMES), function(d)
    abc_band(read.delim(file.path(dir_consensus, "abc_demes", paste0("abc_accepted_", d, ".tsv"))), "Australia", DEMES[[d]])))
  fd <- qband(do.call(rbind, lapply(names(DEMES), function(d) ftraj(Edeme[[d]], "Australia", DEMES[[d]]))))
  pD <- traj_plot(bd, fd, gd, lvd)
} else {
  gd$panel <- factor(gd$panel, lvd)
  pD <- ggplot(gd, aes(g, Ne, group = cMMb, colour = cMMb)) + geom_line(linewidth = 0.3, alpha = 0.8) +
    geom_line(data = gd[abs(gd$cMMb - RATE) < 1e-6, ], colour = "black", linewidth = 0.8) +
    scale_colour_viridis_c(option = "H", name = sprintf("GONE cM/Mb\n(black = %g)", RATE), limits = rng) +
    scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) + facet_wrap(~panel, nrow = 1) +
    labs(x = "Generations before sampling", y = expression(N[e])) +
    theme_bw(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
                                    panel.grid.minor = element_blank(), legend.key.height = unit(0.4, "cm"))
}
save3(pD, "FigS_gone_demes", 7.5, 3.4)
if (Sys.getenv("OT_DEMES_FITS", "1") == "1") save3(lin10(bd, fd, gd, lvd), "FigS_gone_demes_linear", 7.5, 3.4)

# ---- Fig S: consensus score, GONE per rate vs ABC 95 % and fsc2 envelope ---------
gf <- read.delim(file.path(dir_consensus, "consensus_score_gone_features.tsv"))
gf <- gf[gf$cMMb >= params$gone_cmmb_sens[1] - 1e-9 & gf$cMMb <= params$gone_cmmb_sens[2] + 1e-9, ]
fe <- fsc2_features(Epool)
iv <- do.call(rbind, lapply(lv4, function(k) {
  A <- abc[[k]][in95(abc[[k]]), ]
  do.call(rbind, lapply(PARS, function(p) data.frame(invader = k, param = p,
    abc_lo = quantile(A[[p]], 0.025), abc_hi = quantile(A[[p]], 0.975),
    fsc_lo = min(fe[[k]][[p]]), fsc_hi = max(fe[[k]][[p]]))))
}))
# Ne_old: geometric mean of the trajectory at gen 150-200, computed the same way for the three methods
# (Ne_before is the size just older than each method's own bottleneck date: for NA in ABC that is
# mostly Australia's founder NbA, in fsc2 Australia's grown size, so it compares different things)
OLD <- 150:200
old_of <- function(t) tapply(t$Ne[t$g %in% OLD], t$id[t$g %in% OLD], gm)
fs_all <- list.files(file.path(gdir, "calib_noX_dense"), "^Output_Ne_(Australia|USA)_cM[0-9.]+$", full.names = TRUE)
gold <- do.call(rbind, lapply(fs_all, function(f) {
  x <- read.table(f, skip = 1, header = TRUE)
  data.frame(invader = ifelse(grepl("USA", f), "North America", "Australia"), cMMb = round(as.numeric(sub(".*_cM", "", f)), 3),
             Ne_old = gm(x$Geometric_mean[x$Generation %in% OLD]))
}))
gf$cMMb <- round(gf$cMMb, 3); gf <- merge(gf, gold)
Ef <- if (nrow(Epool) > 1500) Epool[sample(nrow(Epool), 1500), ] else Epool
tf <- fsc2_traj(Ef, OLD); ta_ <- abc_traj(P, OLD)
iv <- rbind(iv, do.call(rbind, lapply(lv4, function(k) {
  a <- old_of(ta_[ta_$invader == k & ta_$id %in% which(in95(abc[[k]])), ]); f <- old_of(tf[tf$invader == k, ])
  data.frame(invader = k, param = "Ne_old", abc_lo = quantile(a, 0.025), abc_hi = quantile(a, 0.975), fsc_lo = min(f), fsc_hi = max(f))
})))
PARS5 <- c(PARS, "Ne_old")
gl <- tidyr::pivot_longer(gf[, c("invader", "cMMb", PARS5)], all_of(PARS5), names_to = "param", values_to = "gone")
gl <- merge(gl, iv)
gl$in_abc <- gl$gone >= gl$abc_lo & gl$gone <= gl$abc_hi
gl$in_fsc <- gl$gone >= gl$fsc_lo & gl$gone <= gl$fsc_hi
gl$fit <- factor(ifelse(gl$in_abc & gl$in_fsc, "inside both", ifelse(gl$in_abc | gl$in_fsc, "inside one", "outside both")),
                 c("inside both", "inside one", "outside both"))
plab <- c(T = "Bottleneck time (gen)", Ne_old = "Ne gen 150-200", Ne_before = "Ne just before\nthe bottleneck",
          Ne_after = "Ne after (floor)", Ne_recent = "Ne recent (gen 10-12)")
gl$param <- factor(plab[gl$param], plab); iv$param <- factor(plab[iv$param], plab)
in_core <- function(d) d[d$cMMb >= rng[1] - 1e-9 & d$cMMb <= rng[2] + 1e-9, ]
pS <- ggplot(gl, aes(cMMb, gone)) +
  annotate("rect", xmin = rng[1], xmax = rng[2], ymin = 0, ymax = Inf, fill = "grey95") +
  # method colours as in Fig 4 (consensus_fig4.R): ABC red, fsc2 blue
  geom_rect(data = iv, aes(xmin = -Inf, xmax = Inf, ymin = abc_lo, ymax = abc_hi), inherit.aes = FALSE, fill = "#e34a33", alpha = 0.25) +
  geom_rect(data = iv, aes(xmin = -Inf, xmax = Inf, ymin = fsc_lo, ymax = fsc_hi), inherit.aes = FALSE, fill = "#6baed6", alpha = 0.35) +
  geom_vline(xintercept = RATE, linewidth = 0.3) + geom_vline(xintercept = RATE2, linewidth = 0.3, linetype = 2) +
  # rates outside the literature range (grey background) faded, inside in black; plain points (Lican, 2026-10-28)
  geom_line(linewidth = 0.3, alpha = 0.45) + geom_point(size = 1.2, alpha = 0.45) +
  geom_line(data = in_core(gl), linewidth = 0.3) + geom_point(data = in_core(gl), size = 1.2) +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  facet_grid(param ~ invader, scales = "free_y", switch = "y") +
  labs(x = "GONE recombination rate (cM/Mb)", y = NULL) +
  theme_bw(base_size = 9) + theme(strip.background = element_blank(), strip.placement = "outside",
                                  strip.text = element_text(face = "bold"), panel.grid.minor = element_blank(), legend.position = "bottom")
save3(pS, "FigS_consensus_score", 7, 7.5)

# ---- numbers for the text ---------------------------------------------------------
na <- abc[["North America"]][in95(abc[["North America"]]), ]
q95 <- function(x) quantile(x, c(0.025, 0.975))
num <- list()
add <- function(metric, method, v, note = "") num[[length(num) + 1]] <<- data.frame(metric, method, lo = signif(min(v), 3), hi = signif(max(v), 3), note)
add("NA min Ne (founder / floor)", "ABC (95 % of joint-HPD sims)", q95(na$Ne_after))
add("NA min Ne (founder / floor)", "fsc2 envelope", range(Epool$NBU), sprintf("%g x noise", DMULT))
g_na <- gf[gf$invader == "North America" & gf$cMMb >= rng[1] - 1e-9 & gf$cMMb <= rng[2] + 1e-9, ]
add("NA min Ne (founder / floor)", "GONE 2.0-3.7 cM/Mb", range(g_na$Ne_after))
add("NA founding (gen)", "ABC (95 % of joint-HPD sims)", q95(na$T))
add("NA founding (gen)", "fsc2 envelope", range(Epool$TU))
add("NA gen per year (1971-2020)", "ABC", q95(na$T) / GEN_YEARS)
add("NA gen per year (1971-2020)", "fsc2 envelope", range(Epool$TU) / GEN_YEARS)
comp <- gl[gl$invader == "North America", ]
ok_all <- tapply(comp$fit == "inside both", comp$cMMb, all)
ok_tf  <- tapply(comp$fit == "inside both" | !comp$param %in% plab[c("T", "Ne_after")], comp$cMMb, all)
for (nm in c("all 5 features", "T + Ne after")) {
  ok <- if (nm == "all 5 features") ok_all else ok_tf
  r <- as.numeric(names(ok)[ok])
  if (length(r)) {
    add(sprintf("GONE rates compatible with ABC+fsc2 for NA (%s)", nm), "GONE", r)
    Tg <- gf$T[gf$invader == "North America" & round(gf$cMMb, 2) %in% round(r, 2)]
    add(sprintf("NA bottleneck date at those rates (%s)", nm), "GONE", Tg)
    add(sprintf("NA gen per year at those rates (%s)", nm), "GONE", Tg / GEN_YEARS)
  } else num[[length(num) + 1]] <- data.frame(metric = sprintf("GONE rates compatible with ABC+fsc2 for NA (%s)", nm),
                                               method = "GONE", lo = NA, hi = NA, note = "none")
}
add("Australia founder / current Ne ratio", "fsc2 envelope", range(Epool$NBA / Epool$NAUS), "~1 = no bottleneck")
add("Australia current Ne", "fsc2 envelope", range(Epool$NAUS))
add("Australia founder Ne", "fsc2 envelope", range(Epool$NBA))
num <- do.call(rbind, num)
num$fsc2_points <- length(unique(Epool$point)); num$gone_rate_highlighted <- RATE
write.table(num, file.path(dir_consensus, "consensus_ms_numbers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(num[, 1:5], row.names = FALSE)

# ---- Fig S: trajectory coverage, whole GONE curve vs the ABC / fsc2 bands ------------
# Per GONE rate: fraction of generations 10-200 at which GONE's Ne lies inside the central 50 / 90 / 95 %
# band of the ABC trajectories (accepted sims inside the joint 95 % HPD) and of the fsc2 envelope trajectories.
# Not parameter by parameter: the whole curve, every generation weighted equally.
LEV <- c(0.50, 0.90, 0.95, 0.99); gc <- 10:200
bands_of <- function(t) do.call(rbind, lapply(split(t, list(t$invader, t$g), drop = TRUE), function(x)
  do.call(rbind, lapply(LEV, function(l) data.frame(invader = x$invader[1], g = x$g[1], level = l,
    lo = quantile(x$Ne, (1 - l) / 2), hi = quantile(x$Ne, 1 - (1 - l) / 2))))))
ta_c <- abc_traj(P, gc)
ta_c <- ta_c[(ta_c$invader == "Australia" & ta_c$id %in% which(in95(abc[["Australia"]]))) |
             (ta_c$invader == "North America" & ta_c$id %in% which(in95(abc[["North America"]]))), ]
bc <- rbind(cbind(method = "ABC", bands_of(ta_c)), cbind(method = "fsc2", bands_of(fsc2_traj(Ef, gc))))
gall <- do.call(rbind, lapply(fs_all, function(f) {
  x <- read.table(f, skip = 1, header = TRUE)
  data.frame(invader = ifelse(grepl("USA", f), "North America", "Australia"), cMMb = round(as.numeric(sub(".*_cM", "", f)), 3),
             g = x$Generation, Ne = x$Geometric_mean)
}))
gall <- gall[gall$g %in% gc & gall$cMMb >= params$gone_cmmb_sens[1] - 1e-9 & gall$cMMb <= params$gone_cmmb_sens[2] + 1e-9, ]
cv <- merge(gall, bc)
cv <- aggregate(cbind(inside = Ne >= lo & Ne <= hi) ~ invader + cMMb + method + level, cv, mean)
write.table(cv, file.path(dir_consensus, "consensus_ms_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cv$level <- factor(paste0(100 * cv$level, " % band"), paste0(100 * LEV, " % band"))
pC <- ggplot(cv, aes(cMMb, 100 * inside, colour = method, linetype = level)) +
  annotate("rect", xmin = rng[1], xmax = rng[2], ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_vline(xintercept = RATE, linewidth = 0.3) +
  geom_line(linewidth = 0.5, alpha = 0.45) + geom_point(size = 0.8, alpha = 0.45) +
  geom_line(data = in_core(cv), linewidth = 0.5) + geom_point(data = in_core(cv), size = 0.8) +
  scale_colour_manual(values = c(ABC = "#e34a33", fsc2 = "#2171b5"), name = NULL) +
  geom_vline(xintercept = RATE2, linewidth = 0.3, linetype = 2) +
  scale_linetype_manual(values = c(3, 4, 2, 1), name = NULL) + facet_wrap(~invader, nrow = 1) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "GONE recombination rate (cM/Mb)", y = "% of generations 10-200 inside the band") +
  theme_bw(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                  panel.grid.minor = element_blank(), legend.position = "bottom")
save3(pC, "FigS_consensus_coverage", 7.5, 3.6)
# merged calibration figure (replaces FigureS8_GONE_calibration): A = features per rate, B = trajectory coverage
# calibration set (Lican, 2026-10-29): NA only (Australia's GONE is noisy); every rate whose NA trajectory lies
# >= 50 % of generations 10-200 inside BOTH the ABC and the fsc2 95 % bands; vertical lines in the NA column only
CAL_MIN <- as.numeric(Sys.getenv("OT_CAL_MIN", "0.5"))
c95 <- cv[cv$invader == "North America" & cv$level == "95 % band", ]
cal <- sort(as.numeric(names(which(tapply(c95$inside >= CAL_MIN, c95$cMMb, all)))))
message("calibration set (NA, both 95 % bands >= ", CAL_MIN, "): ", paste(cal, collapse = " "))
write.table(data.frame(cMMb = cal), file.path(dir_consensus, "gone_calibration_rates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# green as GONE in Fig 4, the same lines in both columns: every rate from min(cal) to max(cal), the 2.5 gap included.
# NA (where they were chosen): thin solid, thick = consensus RATE; Australia (comparison only): all thin dotted
# (Lican, 2026-10-29)
# 2026-10-30 (Lican): both columns alike, and the rest of the literature range (grey background) as faint dotted green
vx <- sort(unique(round(c95$cMMb[c95$cMMb >= min(cal) - 1e-9 & c95$cMMb <= max(cal) + 1e-9], 3)))
vr <- setdiff(sort(unique(round(c95$cMMb[c95$cMMb >= rng[1] - 1e-9 & c95$cMMb <= rng[2] + 1e-9], 3))), vx)
vd1 <- data.frame(x = c(vx, vr), lt = rep(c("solid", "dotted"), c(length(vx), length(vr))),
                  lw = c(ifelse(abs(vx - RATE) < 1e-6, 0.9, 0.35), rep(0.3, length(vr))),
                  a = rep(c(0.8, 0.9), c(length(vx), length(vr))),
                  col = rep(c("#1b5e20", "#4daf4a"), c(length(vx), length(vr))))
vd <- rbind(cbind(invader = "North America", vd1), cbind(invader = "Australia", vd1))
vcal <- geom_vline(data = vd, aes(xintercept = x, linetype = I(lt), linewidth = I(lw), alpha = I(a), colour = I(col)))
strip_v <- function(p) { p$layers <- Filter(function(l) !inherits(l$geom, "GeomVline"), p$layers); p }
pC <- strip_v(pC) + vcal; pS <- strip_v(pS) + vcal
# coverage panel: only the 95 % band (the one the calibration uses)
pC$data <- pC$data[pC$data$level == "95 % band", ]
pC$layers <- lapply(pC$layers, function(l) { if (is.data.frame(l$data) && "level" %in% names(l$data)) l$data <- l$data[l$data$level == "95 % band", ]; l })
pC <- suppressMessages(pC + scale_linetype_manual(values = rep(1, 4), guide = "none"))
# coverage on top (whole trajectory), the per-feature scores below; one set of column titles and one x title (Lican, 2026-10-28)
pCt <- pC + labs(x = NULL, y = "% of generations 10-200\ninside the band") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top")
pSb <- pS + theme(strip.text.x = element_blank())
pSC <- patchwork::wrap_plots(pCt, patchwork::plot_spacer(), pSb, ncol = 1, heights = c(1.3, 0.06, 4.4))
save3(pSC, "FigS_gone_calibration", 7.5, 10.5)
best <- cv[cv$level == "95 % band", ]
print(do.call(rbind, lapply(split(best, list(best$invader, best$method)), function(x) head(x[order(-x$inside), c("invader", "method", "cMMb", "inside")], 4))), row.names = FALSE)

# ---- Fig S: fsc2 profile in 2D, founding time x founder Ne (Lican, 2026-10-29) ----------------------------
# every brent vector of the profile in grey, the Fig 4 envelope in red; the line joins the best vector of each
# fixed founding time (A_T* for Australia, U_T* for North America)
fall <- attr(Epool, "all"); fall$env <- fall$lnL >= min(Epool$lnL)
biv <- rbind(data.frame(invader = "Australia", T = fall$TA, N = fall$NBA, env = fall$env, point = fall$point, lnL = fall$lnL, prof = grepl("^A_", fall$point)),
             data.frame(invader = "North America", T = fall$TU, N = fall$NBU, env = fall$env, point = fall$point, lnL = fall$lnL, prof = grepl("^U_", fall$point)))
biv$invader <- factor(biv$invader, c("Australia", "North America"))
ridge <- do.call(rbind, lapply(split(biv[biv$prof, ], list(biv$invader[biv$prof], biv$point[biv$prof]), drop = TRUE), function(x) x[which.max(x$lnL), ]))
ridge <- ridge[order(ridge$invader, ridge$T), ]
pB <- ggplot(biv, aes(T, N)) +
  geom_point(data = biv[!biv$env, ], colour = "grey70", size = 0.3, alpha = 0.3) +
  geom_point(data = biv[biv$env, ], colour = "#d7301f", size = 0.5, alpha = 0.6) +
  geom_line(data = ridge, linewidth = 0.4) + geom_point(data = ridge, size = 1.2, shape = 21, fill = "white") +
  scale_y_log10() + facet_wrap(~invader, scales = "free") +
  labs(x = "Founding time (generations before sampling)", y = "Founder Ne") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_blank())
save3(pB, "FigS_fsc2_profile_2d", 7.5, 3.4)
