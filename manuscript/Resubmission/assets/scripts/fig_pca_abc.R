# fig_pca_abc.R  Fig. 2: (A) global PCA of the five populations (maf >= 5 %, R95) and
# (B) the invasion history inferred by ABC (joint R3 model).
# (A) is the thesis restyle of pca_global_thesis.R: star segments from each sample to its
#     population centroid and in-plot population names in the population colour.
# (B) is abc_history_plot() from _abc_history.R (the tree of fig_abc_thesis.R).
# Inputs (read-only; no recomputation):
#   02_structure/ld_prune_robustness/files/snps_r02.rds (-> pca_r02.rds)
#   06_simulations/abc/files/abc_estimates_R1R3.csv
# Outputs:
#   manuscript/Resubmission/assets/figures/Figure2_PCA_ABC_history.{png,svg,pdf}
# Run from the repo root Onthophagus/ (working dir):
#   Rscript manuscript/Resubmission/assets/scripts/fig_pca_abc.R

source("manuscript/Resubmission/assets/scripts/_assets_config.R")
source("manuscript/Resubmission/assets/scripts/_abc_history.R")
library(patchwork)

# --- (A) global PCA, stars + coloured labels --------------------------------------
# PCA of the LD-pruned set (one SNP per locus, r2 <= 0.2; 12,412 SNPs), cached in the ld_prune branch
# the first time (snpR PCA of ld_prune_robustness/files/snps_r02.rds, as ld_prune_robustness.R).
f_pca <- file.path(dir_ld_prune, "pca_r02.rds")
if (!file.exists(f_pca)) saveRDS(run_global_pca(readRDS(file.path(dir_ld_prune, "snps_r02.rds"))), f_pca)
pca <- readRDS(f_pca)
df <- pca$data$pca %>%
  dplyr::mutate(Country = factor(ifelse(Country == "USA", "North America", Country),
                                 levels = pop_levels)) %>%
  dplyr::group_by(Country) %>%
  dplyr::mutate(c1 = mean(PC1), c2 = mean(PC2)) %>%
  dplyr::ungroup()
cents <- df %>% dplyr::distinct(Country, c1, c2)
# population names beside their cluster at the centroid's height (Lican 2026-10-24): Spain, France and Australia to
# the right, Italy and North America to the left; the label sits just beyond the cluster's horizontal extent
ext <- df %>% dplyr::group_by(Country) %>% dplyr::summarise(xmin = min(PC1), xmax = max(PC1))
cents <- dplyr::left_join(cents, ext, by = "Country") %>%
  dplyr::mutate(right = Country %in% c("Spain", "France", "Australia"),
                lx = ifelse(right, xmax + 0.006, xmin - 0.006), hj = ifelse(right, 0, 1),
                lab = sub("North America", "North\nAmerica", Country))
light <- vapply(global_pca_cols, function(cl) grDevices::colorRampPalette(c(cl, "white"))(10)[7], "")
p_pca <- ggplot(df, aes(PC1, PC2)) +
  geom_segment(aes(xend = c1, yend = c2, col = Country), linewidth = 0.3, alpha = 0.6) +
  geom_point(aes(bg = Country), pch = 21, size = 1.3, alpha = 0.8, stroke = 0.3) +
  # (fill as I(): the point fill comes from the bg scale, which is the fill scale) population names on a light tint of the population colour, black text
  geom_label(data = cents, aes(lx, c2, label = lab, fill = I(light[as.character(Country)]), hjust = hj), colour = "black", size = 2.9,
             label.size = 0, label.r = unit(1, "mm"), lineheight = 0.85) +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  scale_color_manual(values = global_pca_cols, aesthetics = c("colour", "bg")) +
  labs(x = paste0("PC1 (", round(pca$pca_loadings[1], 2), " %)"),
       y = paste0("PC2 (", round(pca$pca_loadings[2], 2), " %)")) +
  theme_bw(base_size = 9) +
  theme(legend.position = "none")

# --- (B) ABC invasion history -------------------------------------------------------
p_abc <- abc_history_plot(base = 9, txt = 0.95)

fig <- p_pca + p_abc + plot_layout(widths = c(1, 1.45)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold"))

save_fig(fig, "Figure2_PCA_ABC_history", width = 19, height = 10, dpi = 400)
message("fig_pca_abc.R completed successfully")
