# consensus_fig4.R  Manuscript Fig 4 {#fig:gone} (canonical 2026-10-29, Lican), styled after the old
# Figure4_GONE_ABC_demography: Australia on top, North America below, invader colour only in the strip.
# ABC 95 % band of the trajectories (accepted sims inside the joint 95 % HPD; red, median line) and fsc2
# likelihood envelope (DMULT x between-run noise; light blue, median line), both light so GONE reads on top;
# GONE 2.0-3.7 cM/Mb in green, the consensus rate darker and thicker. Chosen over a parametric-box variant.
#
# Environment: OT_GONE_RATE (default 2.625), OT_FSC2_DMULT (default 2),
#              OT_MS_COPY=1 also copies to manuscript/Resubmission/assets/figures/Figure4_GONE_ABC_demography.*
# Outputs: results/ms/Fig4_demography_consensus.{png,pdf,svg}
#
#   Rscript 04_demography/consensus/scripts/consensus_fig4.R

source("project_tools/config.R")
source("04_demography/consensus/scripts/consensus_helpers.R")

RATE  <- as.numeric(Sys.getenv("OT_GONE_RATE", "2.625"))
DMULT <- as.numeric(Sys.getenv("OT_FSC2_DMULT", "2"))
rng   <- params$gone_cmmb_core
PARS  <- c("T", "Ne_before", "Ne_after", "Ne_recent")
GMAX  <- 200; gg <- 1:GMAX
LV    <- c("Australia", "North America")
out   <- file.path(dir_consensus_res, "ms"); dir.create(out, FALSE, TRUE)
set.seed(1)
COL <- c(gone = "#4daf4a", gone_hl = "#1b5e20", fsc2 = "#6baed6", fsc2_line = "#2171b5", abc = "#e34a33")
STRIP <- c(Australia = "#E6D5F7", `North America` = "#E3F3D0")   # old figure: Australia violet, USA green

# ---- data (same definitions as consensus_ms_figures.R) ------------------------------
Q <- function(x, p) unname(quantile(x, p))
fb <- Sys.glob(file.path(dir_consensus, "fsc2_profile", "runs", "*", "run*", "OT", "OT.brent_lhoods"))
best <- fsc2_read(Sys.glob(file.path(dir_consensus, "fsc2_profile", "runs", "*", "run*", "OT", "OT.bestlhoods")))
noise <- median(tapply(best$lnL, best$point, function(v) sd(sort(v, decreasing = TRUE)[1:min(5, length(v))])))
fr <- if (length(fb)) fsc2_read(fb) else best
fr <- fr[is.finite(fr$lnL) & fr$NBA > 0 & fr$NBU > 0, ]
E <- fr[fr$lnL >= max(fr$lnL) - DMULT * noise, ]
message(nrow(E), " fsc2 vectors in the envelope")
Es <- if (nrow(E) > 1500) E[sample(nrow(E), 1500), ] else E

P <- read.delim(file.path(dir_consensus, "abc_joint_accepted_params.tsv"))
abc <- abc_features(P)
keep <- lapply(setNames(LV, LV), function(k) hpd_level(abc[[k]][, PARS], abc[[k]][, PARS]) < 0.95)

band <- function(t) do.call(rbind, lapply(split(t, list(t$invader, t$g), drop = TRUE), function(x)
  data.frame(panel = x$invader[1], g = x$g[1], lo = Q(x$Ne, 0.025), med = Q(x$Ne, 0.5), hi = Q(x$Ne, 0.975))))
ta <- abc_traj(P, gg)
ta <- ta[(ta$invader == "Australia" & ta$id %in% which(keep$Australia)) |
         (ta$invader == "North America" & ta$id %in% which(keep[["North America"]])), ]
b_abc <- band(ta); b_fsc <- band(fsc2_traj(Es, gg))

gdir <- "04_demography/gone/files/calib_noX_dense"
fs <- list.files(gdir, "^Output_Ne_(Australia|USA)_cM[0-9.]+$", full.names = TRUE)
gone <- do.call(rbind, lapply(fs, function(f) {
  x <- read.table(f, skip = 1, header = TRUE)
  data.frame(panel = ifelse(grepl("USA", f), "North America", "Australia"),
             cMMb = round(as.numeric(sub(".*_cM", "", f)), 3), g = x$Generation, Ne = x$Geometric_mean)
}))
gone <- gone[gone$cMMb >= rng[1] - 1e-9 & gone$cMMb <= rng[2] + 1e-9 & gone$g >= 10 & gone$g <= GMAX, ]
dh <- abs(gone$cMMb - RATE); ghl <- gone[dh <= min(dh) + 1e-6, ]
# calibration rates (FigS_gone_calibration, consensus_ms_figures.R): every grid rate from min to max of the set,
# solid; the rest of the literature range faint dotted (Lican, 2026-10-30)
cal <- read.delim(file.path(dir_consensus, "gone_calibration_rates.tsv"))$cMMb
gone$cal <- gone$cMMb >= min(cal) - 1e-9 & gone$cMMb <= max(cal) + 1e-9

# ---- plot ----------------------------------------------------------------------------
fix <- function(d) { d$panel <- factor(d$panel, LV); d }
b_abc <- fix(b_abc); b_fsc <- fix(b_fsc); gone <- fix(gone); ghl <- fix(ghl)
p <- ggplot() +
  # light ribbons + thin median lines so GONE stays on top visually (Lican, 2026-10-29)
  geom_ribbon(data = b_abc, aes(g, ymin = lo, ymax = hi, fill = "ABC"), alpha = 0.25) +
  geom_ribbon(data = b_fsc, aes(g, ymin = lo, ymax = hi, fill = "fsc2"), alpha = 0.25) +
  geom_line(data = b_abc, aes(g, med), colour = COL[["abc"]], linewidth = 0.4, alpha = 0.7) +
  geom_line(data = b_fsc, aes(g, med), colour = COL[["fsc2_line"]], linewidth = 0.4, alpha = 0.7) +
  geom_line(data = gone[!gone$cal, ], aes(g, Ne, group = cMMb), colour = COL[["gone"]], linewidth = 0.3, alpha = 0.5, linetype = "dotted") +
  geom_line(data = gone[gone$cal, ], aes(g, Ne, group = cMMb), colour = COL[["gone"]], linewidth = 0.45, alpha = 0.9) +
  geom_line(data = ghl, aes(g, Ne, group = cMMb, colour = sprintf("GONE %g cM/Mb", RATE)), linewidth = 0.9) +
  scale_colour_manual(values = COL[["gone_hl"]], name = NULL) +
  scale_fill_manual(values = c(ABC = COL[["abc"]], fsc2 = COL[["fsc2"]]),
                    labels = c(ABC = "ABC 95 %", fsc2 = sprintf("fsc2 envelope (%g x noise)", DMULT)), name = NULL) +
  scale_y_log10(labels = scales::label_comma(), breaks = 10^(1:7)) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  facet_wrap(~panel, ncol = 1, strip.position = "right") +
  # solid vs dotted GONE rates are explained in the manuscript legend, not on the figure (Lican, 2026-10-30)
  labs(x = "Generations before sampling", y = expression(N[e])) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(size = 10))
g <- ggplotGrob(p)                      # colour each facet strip by invader
i <- which(grepl("strip", g$layout$name)); i <- i[order(g$layout$t[i])]
for (k in seq_along(i)) {
  s <- g$grobs[[i[k]]]$grobs[[1]]; j <- which(grepl("rect", s$childrenOrder))
  s$children[[j]]$gp$fill <- STRIP[[k]]; s$children[[j]]$gp$col <- NA
  g$grobs[[i[k]]]$grobs[[1]] <- s
}
for (ext in c("png", "pdf", "svg"))
  ggsave(file.path(out, paste0("Fig4_demography_consensus.", ext)), g, width = 6.5, height = 6.2, dpi = 300, bg = "white")
if (Sys.getenv("OT_MS_COPY") == "1")
  file.copy(file.path(out, paste0("Fig4_demography_consensus.", c("png", "pdf", "svg"))),
            file.path("manuscript/Resubmission/assets/figures", paste0("Figure4_GONE_ABC_demography.", c("png", "pdf", "svg"))),
            overwrite = TRUE)
