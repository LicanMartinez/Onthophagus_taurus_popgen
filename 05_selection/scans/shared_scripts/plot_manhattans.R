# plot_manhattans.R  One Manhattan per metric of the harmonized scans, for one sigma (D8).
# Reads the saved window tables; computes nothing. One row per population or pair,
# shared y axis within the figure; red = BY-FDR < 0.05 of the track's own p
# (bootstrap for Fst/PBS/pi/D; empirical percentile for CLR/LD). The DCMS figures
# (Manhattan + tracks per lineage) are drawn by dcms/scripts/dcms.R.
#
# Env:     OT_SIGMA, OT_REPEAT_MASK, OT_UNIT (gene -> scans/)
# Inputs:  shared_files/windows/af_windows_<var_tag>.rds ; {ld,clr}/files/<ld|clr>_windows_<var_tag>.rds
# Outputs: one folder per metric: other_metrics/{pbs,pi,clr,ld,fst,tajimaD}/
#          manhattan_<metric>_<var_tag>.png

source("05_selection/scans/shared_scripts/scan_config.R")
source("05_selection/scans/shared_scripts/window_kernel.R")
suppressPackageStartupMessages(library(ggplot2))
fdr <- params$dcms_fdr

src <- c(af = "shared_files/windows", clr = "other_metrics/clr/files", ld = "other_metrics/ld/files")
out_dir <- setNames(file.path("other_metrics", c("pbs", "pi", "clr", "ld", "fst", "tajimaD")), c("pbs", "pi", "clr", "ld", "fst", "D"))
cols <- c("metric", "group", "chr", "position", "value", "padj")
tr <- do.call(rbind, lapply(names(src), function(a)
  readRDS(file.path(gs_root, src[[a]], paste0(a, "_windows_", var_tag, ".rds")))[, cols]))
tr <- tr[!is.na(tr$value), ]
tr$chr <- factor(tr$chr, levels = scan_chroms)
tr$sig <- !is.na(tr$padj) & tr$padj < fdr
tr$band <- factor(match(as.character(tr$chr), scan_chroms) %% 2)

theme_scan <- theme_bw(base_size = 8) +
  theme(panel.spacing.x = unit(0.4, "mm"), axis.text.x = element_text(size = 5),
        strip.text.y = element_text(angle = 0), legend.position = "none")
pt <- if (scan_sigma <= 10) 0.15 else 0.3
labs_m <- c(fst = "Fst (Hudson)", pbs = "PBS", pi = "pi (per site)", D = "Tajima's D",
            clr = "SweepFinder2 CLR", ld = "mean CLD (r^2)")
test_m <- c(fst = "bootstrap", pbs = "bootstrap", pi = "bootstrap, low tail", D = "bootstrap, low tail",
            clr = "empirical percentile", ld = "empirical percentile")

for (m in names(labs_m)) {
  d <- tr[tr$metric == m, ]
  if (!nrow(d)) next
  ng <- length(unique(d$group))
  p <- ggplot(d, aes(position / 1e6, value)) +
    geom_point(aes(colour = band), size = pt) +
    geom_point(data = d[d$sig, ], colour = "firebrick", size = pt * 2) +
    scale_colour_manual(values = c(`0` = "grey55", `1` = "grey25")) +
    facet_grid(group ~ chr, scales = "free_x", space = "free_x") +
    labs(x = "Position (Mb)", y = labs_m[[m]],
         title = sprintf("%s, sigma %g kb (%s)%s; red = BY-FDR < %.2f (%s); X = chr8, ranked apart",
                         labs_m[[m]], scan_sigma,
                         if (scan_unit == "gene") "one window per gene model" else sprintf("step %g kb", scan_step_bp / 1000),
                         if (nzchar(mask_sfx)) paste0(", mask ", repeat_mask) else "", fdr, test_m[[m]])) +
    theme_scan
  f <- file.path(scan_dir(out_dir[[m]]), paste0("manhattan_", m, "_", var_tag, ".png"))
  ggsave(f, p, width = 14, height = 1.2 + 1.1 * ng, dpi = 200, limitsize = FALSE)
  message(f)
}
