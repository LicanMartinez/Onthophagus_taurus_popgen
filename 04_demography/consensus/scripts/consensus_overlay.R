# consensus_overlay.R  ABC and GONE on the same axes, per invader, plus a schematic of what fsc2
# and msprime will add.
#
# Per invader, x = founding / bottleneck time (generations before sampling), y = Ne before
# founding, Ne after founding, Ne 10 generations ago. Layers:
#   grey band   historical window: introduction 1960-1975, sampled ~2021 (collections
#               2017-2022), 1-2.5 generations / year
#   contours    ABC joint posterior (consensus_abc_joint.R); grey dots = ABC prior
#   points      GONE, one per cM/Mb, coloured by rate; only the core range 2.0-3.7 (params$gone_cmmb_core);
#               red ring = canonical 3.25
# The schematic figure is an ILLUSTRATION with invented numbers (not results): the shape of
# an fsc2 likelihood profile over fixed T, and of an msprime + GONE posterior-predictive check.
#
# Inputs:  04_demography/consensus/files/{abc_joint_accepted,abc_joint_prior,gone_points}.tsv
# Outputs: 04_demography/consensus/results/consensus_{australia,northamerica}.{pdf,png}
#          04_demography/consensus/results/fsc2_msprime_schematic.{pdf,png}
#
#   Rscript 04_demography/consensus/scripts/consensus_overlay.R

source("project_tools/config.R")

SAMPLING_YEAR <- 2021
INTRO_WINDOW  <- c(1960, 1975)
band <- c((SAMPLING_YEAR - INTRO_WINDOW[2]) * params$gen_per_year[1],
          (SAMPLING_YEAR - INTRO_WINDOW[1]) * params$gen_per_year[2])

post  <- read.delim(file.path(dir_consensus, "abc_joint_accepted.tsv"))
prior <- read.delim(file.path(dir_consensus, "abc_joint_prior.tsv"))
set.seed(1); prior <- prior[sample(nrow(prior), min(nrow(prior), 4000)), ]   # thinned for plotting
# dense GONE grid (0.125 cM/Mb inside 1.75-4.875) when present, else the coarse 0.25 grid
f_gone <- file.path(dir_consensus, "gone_points_noX_dense.tsv")
if (!file.exists(f_gone)) f_gone <- file.path(dir_consensus, "gone_points.tsv")
gone  <- read.delim(f_gone)
gone  <- gone[order(gone$invader, gone$cMMb), ]   # path joins neighbouring rates in order
gone  <- gone[gone$cMMb >= params$gone_cmmb_core[1] - 1e-9 & gone$cMMb <= params$gone_cmmb_core[2] + 1e-9, ]   # plot the core range only

ycols <- c(Ne_before = "Ne before founding", Ne_after = "Ne after founding (bottleneck)", Ne_10 = "Ne 10 generations ago")

panel <- function(inv, yv) {
  pr <- prior[prior$invader == inv, ]; po <- post[post$invader == inv, ]; go <- gone[gone$invader == inv, ]
  # North America also carries the older Italy -> Australia bottleneck (bridgehead): GONE in NA may
  # lock onto it. Same accepted sims, x = tiA; y = Italy Ne before, Australian founder NbA after,
  # NA's own Ne 10 gen ago (rows of the two invaders are the same sims in the same order)
  au <- post[post$invader == "Australia", ]; na <- post[post$invader == "North America", ]
  po2 <- data.frame(T = au$T, Ne_before = au$Ne_before, Ne_after = au$Ne_after, Ne_10 = na$Ne_10)
  ggplot() +
    annotate("rect", xmin = band[1], xmax = band[2], ymin = 0, ymax = Inf, fill = "grey90", alpha = 0.6) +
    geom_point(data = pr, aes(T, .data[[yv]]), colour = "grey75", size = 0.3) +
    geom_density_2d(data = po, aes(T, .data[[yv]]), colour = "black", linewidth = 0.3, bins = 5) +
    { if (inv == "North America") geom_density_2d(data = po2, aes(T, .data[[yv]]), colour = "steelblue",
                                                  linetype = 2, linewidth = 0.3, bins = 5) } +
    geom_path(data = go, aes(T, .data[[yv]], colour = cMMb), linewidth = 0.4) +
    geom_point(data = go, aes(T, .data[[yv]], colour = cMMb, alpha = in_range), size = 2.2) +
    geom_point(data = go[go$canonical, ], aes(T, .data[[yv]]), shape = 21, colour = "red", size = 4.5, stroke = 1.1) +
    scale_colour_viridis_c(option = "H", name = "GONE cM/Mb") +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    scale_y_log10() + coord_cartesian(xlim = c(0, 200)) +
    labs(x = "Founding / bottleneck time (generations before sampling)", y = ycols[[yv]]) +
    theme_bw(base_size = 9)
}

for (inv in c("Australia", "North America")) {
  p <- patchwork::wrap_plots(lapply(names(ycols), function(v) panel(inv, v)), ncol = 3, guides = "collect") +
    patchwork::plot_annotation(
      title = sprintf("%s: ABC joint posterior (contours; grey dots = prior) vs GONE over cM/Mb (points)", inv),
      subtitle = sprintf("grey band = introduction %d-%d, sampled %d, %g-%g gen/yr; red ring = 3.25 cM/Mb; GONE core range 2.0-3.7%s",
                         INTRO_WINDOW[1], INTRO_WINDOW[2], SAMPLING_YEAR, params$gen_per_year[1], params$gen_per_year[2],
                         if (inv == "North America") "\nblack = ABC Australia -> NA founding (tiU); blue dashed = ABC Italy -> Australia founding (tiA; before = Italy, after = NbA), inherited by NA" else ""))
  stem <- file.path(dir_consensus_res, paste0("consensus_", tolower(gsub(" ", "", inv))))
  ggsave(paste0(stem, ".pdf"), p, width = 13, height = 4.3)
  ggsave(paste0(stem, ".png"), p, width = 13, height = 4.3, dpi = 200)
}

# ---- schematic (invented numbers) -------------------------------------------
Tg <- seq(40, 175, by = 5)
prof <- data.frame(T = Tg, Nb = 6 * Tg, lnL = -0.5 * ((Tg - 70) / 45)^2)  # constant drift T/Nb: the ridge
s1 <- ggplot(prof, aes(T, lnL)) + geom_line() + geom_point() +
  annotate("rect", xmin = band[1], xmax = band[2], ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.5) +
  labs(title = "A. fsc2 profile: fix T, optimise the rest",
       subtitle = "max log-likelihood at each fixed T; flat = SFS cannot date it", x = "fixed T (gen)", y = "max ln L") +
  theme_bw(base_size = 9)
s2 <- ggplot(prof, aes(T, Nb)) +
  geom_ribbon(aes(ymin = Nb / 2, ymax = Nb * 2), fill = "steelblue", alpha = 0.3) +
  geom_line() + geom_point(aes(size = exp(lnL)), show.legend = FALSE) + scale_y_log10() +
  labs(title = "B. fsc2 profile: best founder Ne given T",
       subtitle = "the ridge itself (drift ~ T / Nb); goes onto the consensus panels", x = "fixed T (gen)", y = "best Ne after founding") +
  theme_bw(base_size = 9)
g <- 1:150
obs <- data.frame(g, Ne = ifelse(g < 30, 4000 * exp(-(30 - g) * 0) , ifelse(g < 66, 430 + (g - 30) * 5, 9000)))
sims <- do.call(rbind, lapply(1:40, function(i) {
  f <- exp(rnorm(1, 0, 0.35)); s <- round(rnorm(1, 0, 8))
  data.frame(sim = i, g, Ne = obs$Ne[pmin(pmax(g + s, 1), 150)] * f)
}))
s3 <- ggplot() + geom_line(data = sims, aes(g, Ne, group = sim), colour = "grey70", linewidth = 0.3) +
  geom_line(data = obs, aes(g, Ne), colour = "red", linewidth = 0.9) + scale_y_log10() +
  labs(title = "C. msprime check: simulate, then run GONE on the simulations",
       subtitle = "grey = GONE on genomes simulated from ABC/fsc2 draws (with recombination); red = observed GONE",
       x = "generations before sampling", y = "Ne (GONE)") + theme_bw(base_size = 9)
p <- (s1 | s2) / s3 + patchwork::plot_annotation(title = "ILLUSTRATION (invented numbers): what fsc2 and msprime will add")
ggsave(file.path(dir_consensus_res, "fsc2_msprime_schematic.pdf"), p, width = 10, height = 7)
ggsave(file.path(dir_consensus_res, "fsc2_msprime_schematic.png"), p, width = 10, height = 7, dpi = 200)
