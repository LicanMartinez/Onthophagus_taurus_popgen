# pca_global_thesis.R  Thesis variant of the global PCA (Fig. 1.1, cap. 1) + MDS
# Same PCA as pca_global.R (read from its pca.rds, no recomputation), restyled:
#   - "star" segments from each sample to its population centroid (no ellipses)
#   - in-plot population names, coloured like the population (no legend)
# plus a classical MDS (cmdscale) on pairwise IBS distances of the same SNPs, as an
# alternative ordination. Unlike PCA on the standardised genotype matrix, IBS-MDS
# ignores allele-frequency scaling and handles missing genotypes pairwise.
# Inputs:  02_structure/pca_global/files/pca.rds
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf05.rds
# Outputs: 02_structure/pca_global/results/fig_pca_global_thesis.{png,pdf}
#          02_structure/pca_global/results/fig_mds_global_thesis.{png,pdf}
#          02_structure/pca_global/files/mds_ibs.rds

source("project_tools/config.R")

pca <- readRDS(file.path(dir_pca_global, "pca.rds"))$pca

pop_levels <- c("Spain", "France", "Italy", "Australia", "North America")

star_plot <- function(df, xlab, ylab) {
  df <- df %>%
    dplyr::mutate(Country = factor(ifelse(Country == "USA", "North America", Country),
                                   levels = pop_levels)) %>%
    dplyr::group_by(Country) %>%
    dplyr::mutate(c1 = mean(D1), c2 = mean(D2)) %>%
    dplyr::ungroup()
  cents <- df %>% dplyr::distinct(Country, c1, c2)
  ggplot(df, aes(D1, D2)) +
    geom_segment(aes(xend = c1, yend = c2, col = Country), linewidth = 0.3, alpha = 0.6) +
    geom_point(aes(fill = Country), pch = 21, size = 1.6, alpha = 0.8, stroke = 0.3) +
    ggrepel::geom_text_repel(data = cents, aes(c1, c2, label = Country, col = Country),
                             fontface = "bold", size = 3.6, bg.color = "grey15", bg.r = 0.12,
                             box.padding = 1.2, min.segment.length = Inf, seed = 1) +
    scale_fill_manual(values = global_pca_cols) +
    scale_color_manual(values = global_pca_cols) +
    theme_bw() +
    theme(legend.position = "none") +
    labs(x = xlab, y = ylab)
}

# --- PCA (stars) -------------------------------------------------------------
pca_df <- pca$data$pca %>% dplyr::rename(D1 = PC1, D2 = PC2)
p_pca <- star_plot(pca_df,
                   paste0("PC1 (", round(pca$pca_loadings[1], 2), " %)"),
                   paste0("PC2 (", round(pca$pca_loadings[2], 2), " %)"))

# --- MDS on IBS distance -----------------------------------------------------
mds_out <- file.path(dir_pca_global, "mds_ibs.rds")
if (!file.exists(mds_out)) {
  snps <- readRDS(file.path(dir_snpr, "snps_maf05.rds"))
  G <- snpR::format_snps(snps, output = "sn", interpolate = FALSE)
  G <- as.matrix(G[, snps@sample.meta$sampID])             # loci x samples, 0/1/2/NA
  n <- ncol(G)
  D <- matrix(0, n, n, dimnames = list(colnames(G), colnames(G)))
  for (i in seq_len(n)) D[, i] <- colMeans(abs(G - G[, i]), na.rm = TRUE) / 2
  mds <- cmdscale(as.dist(D), k = 2, eig = TRUE)
  saveRDS(list(mds = mds, meta = snps@sample.meta), mds_out)
}
m <- readRDS(mds_out)
var_expl <- 100 * m$mds$eig[1:2] / sum(m$mds$eig[m$mds$eig > 0])
mds_df <- m$meta %>% dplyr::mutate(D1 = m$mds$points[, 1], D2 = m$mds$points[, 2])
p_mds <- star_plot(mds_df,
                   paste0("MDS1 (", round(var_expl[1], 2), " %)"),
                   paste0("MDS2 (", round(var_expl[2], 2), " %)"))

for (ext in c("png", "pdf")) {
  ggsave(file.path(dir_pca_global_res, paste0("fig_pca_global_thesis.", ext)), p_pca,
         width = 11, height = 10, units = "cm", dpi = 400, bg = "white")
  ggsave(file.path(dir_pca_global_res, paste0("fig_mds_global_thesis.", ext)), p_mds,
         width = 11, height = 10, units = "cm", dpi = 400, bg = "white")
}
message("pca_global_thesis.R completed successfully")
