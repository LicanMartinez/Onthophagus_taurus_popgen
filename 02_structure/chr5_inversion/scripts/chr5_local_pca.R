# chr5_local_pca.R  Is the chr5 divergence block a polymorphic inversion?
# Multi-metric selection WP (D6/WP7). In the native range a subset of beetles
# (both sexes) has ~2x autosomal heterozygosity on chr5 and Spain is highly
# divergent there. A segregating inversion predicts, for SNPs inside it:
#   - PCA of the block splits samples into 3 groups (two homokaryotypes + the
#     heterokaryotype in the middle), and the middle group is the high-het one;
#   - the split holds along the whole block and stops at its breakpoints.
# Local PCA in sliding SNP windows (lostruct-style, PC1 only) locates those edges.
#
# Inputs:  dir_pop_maf05/populations.snps.vcf (chr5 only)
#          path_sex (recorded sex) ; popmap_countries.txt
# Outputs: 02_structure/chr5_inversion/{files,results}/block_pca_bypop{,_panels}.png, karyotypes.tsv,
#          local_pc1.tsv ; accessory/{block_pca,block_pca_bypop_centroids,local_pc1_track}.png

source("project_tools/config.R")
files_dir <- "02_structure/chr5_inversion/files"   # tables
res_dir <- "02_structure/chr5_inversion/results"   # figures
acc_dir <- file.path(res_dir, "accessory")  # non-canonical figure variants
for (d in c(files_dir, acc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
chr <- "chr5"; win_snps <- 100

l <- readLines(file.path(dir_pop_maf05, "populations.snps.vcf"))
hdr <- strsplit(grep("^#CHROM", l, value = TRUE), "\t", fixed = TRUE)[[1]]
l <- l[!startsWith(l, "#")]; l <- l[sub("\t.*", "", l) == chr]
f <- strsplit(l, "\t", fixed = TRUE); rm(l)
pos <- as.integer(vapply(f, `[`, "", 2))
gt <- do.call(rbind, lapply(f, function(x) substr(x[10:length(x)], 1, 3))); rm(f)
g <- matrix(NA_real_, nrow(gt), ncol(gt))
g[gt == "0/0"] <- 0; g[gt == "0/1" | gt == "1/0"] <- 1; g[gt == "1/1"] <- 2
samples <- hdr[10:length(hdr)]
o <- order(pos); pos <- pos[o]; g <- g[o, ]; gt <- gt[o, ]

pm <- read.table("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries.txt",
                 col.names = c("sample", "Country"))
sx <- read.table(path_sex, sep = "\t", header = TRUE)
meta <- data.frame(sample = samples, Country = pm$Country[match(samples, pm$sample)],
                   sex = sx$sex[match(samples, sx$sample)])

impute <- function(m) { mu <- rowMeans(m, na.rm = TRUE); i <- which(is.na(m), arr.ind = TRUE)
  m[i] <- mu[i[, 1]]; m }
pc_of <- function(m) {
  m <- impute(m); m <- m[apply(m, 1, var) > 0, , drop = FALSE]
  prcomp(t(m), center = TRUE, scale. = FALSE)
}

# --- block PCA (2-12 Mb, the Fst block) ----------------------------------------
blk <- pos >= 2e6 & pos <= 12e6
p <- pc_of(g[blk, ])
meta$PC1 <- p$x[, 1]; meta$PC2 <- p$x[, 2]
meta$het_block <- colMeans(gt[blk, ] == "0/1" | gt[blk, ] == "1/0", na.rm = TRUE)
# Three arrangements, read off the block PCA (2026-10-13): A (all invasives,
# part of Italy/France), B (Italy/France; B/B at PC1 ~ 42, low het), C (Spain;
# C/C at PC2 ~ -27, low het). Heterokaryotypes sit between their homokaryotypes
# and carry the highest heterozygosity. Cut-offs are on the plotted PCs.
meta$karyo <- with(meta, dplyr::case_when(
  PC2 < -20                          ~ "C/C",
  PC1 > 35                           ~ "B/B",
  PC1 > 25 & PC2 < 0                 ~ "B/C",
  PC1 > 12 & PC2 > 0                 ~ "A/B",
  PC1 > 5  & PC2 < -10               ~ "A/C",
  TRUE                               ~ "A/A"))
message("Block PCA groups (n, median het):")
print(meta %>% group_by(karyo) %>% summarise(n = n(), het = median(het_block), .groups = "drop"))
print(table(meta$Country, meta$karyo))
write.table(meta, file.path(files_dir, "karyotypes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# HWE of the putative karyotype within each native population
al <- do.call(rbind, strsplit(meta$karyo, "/", fixed = TRUE))
freq <- data.frame(Country = rep(meta$Country, 2), arr = c(al[, 1], al[, 2])) %>%
  dplyr::count(Country, arr) %>% group_by(Country) %>% mutate(freq = round(n / sum(n), 2)) %>%
  dplyr::select(-n) %>% tidyr::pivot_wider(names_from = arr, values_from = freq, values_fill = 0)
message("Arrangement frequencies:"); print(freq)
# HWE: observed vs expected heterokaryotypes (two-arrangement case per population)
hwe <- meta %>% group_by(Country) %>%
  summarise(n = n(), het_obs = sum(substr(karyo, 1, 1) != substr(karyo, 3, 3)), .groups = "drop") %>%
  dplyr::left_join(freq, by = "Country") %>%
  mutate(het_exp = round(n * (1 - (A^2 + B^2 + C^2)), 1))
print(hwe)
write.table(freq, file.path(files_dir, "arrangement_freq.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ve <- round(100 * p$sdev[1:2]^2 / sum(p$sdev^2), 1)
axes0 <- list(geom_hline(yintercept = 0, linewidth = 0.3), geom_vline(xintercept = 0, linewidth = 0.3))
no_minor <- theme(panel.grid.minor = element_blank())
# karyotype palette shared with chr5_karyotype_tracks.R (ellipse ordering)
pal <- c("A/A" = "#E9C23F", "A/B" = "#5AAE61", "B/B" = "#3567B0",
         "A/C" = "#E8862A", "B/C" = "#8E5CB5", "C/C" = "#C8423B")
pd <- meta
pd$karyo <- factor(pd$karyo, levels = names(pal))
pd$Country <- factor(pd$Country, levels = c("Spain", "France", "Italy", "Australia", "USA"))
# Accessory: colour = karyotype, shape = population (natives solid, invasives open)
gp <- ggplot(pd, aes(PC1, PC2, colour = karyo, fill = karyo, shape = Country)) +
  axes0 + geom_point(size = 2.2, stroke = 0.7, alpha = 0.75) +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       title = "chr5 2-12 Mb: PCA of all samples", colour = "Karyotype", fill = "Karyotype",
       shape = "Population") +
  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
  scale_shape_manual(values = c(Spain = 15, France = 17, Italy = 16, Australia = 8, USA = 4)) +
  theme_bw(base_size = 9) + no_minor
for (ext in "png") ggsave(file.path(acc_dir, paste0("block_pca.", ext)), gp,
                                    width = 15, height = 10, units = "cm", dpi = 300)
# Variant: colour = population (global PCA palette), shape = karyotype
# (homokaryotypes filled, heterokaryotypes as line symbols)
pop_cols <- setNames(global_pca_cols, c("Spain", "France", "Italy", "Australia", "USA"))
k_shapes <- c("A/A" = 22, "B/B" = 24, "C/C" = 21, "A/B" = 14, "A/C" = 10, "B/C" = 13)
# Karyotype ellipses (95% normal; groups with < 4 samples get a fixed-radius circle)
th <- seq(0, 2 * pi, length.out = 100)
ell <- do.call(rbind, lapply(split(pd, pd$karyo, drop = TRUE), function(d) {
  m <- c(mean(d$PC1), mean(d$PC2))
  xy <- if (nrow(d) >= 4) {
    e <- eigen(cov(cbind(d$PC1, d$PC2))); r <- sqrt(qchisq(0.95, 2) * pmax(e$values, 0.5))
    t(m + e$vectors %*% (rbind(cos(th), sin(th)) * r))
  } else cbind(m[1] + 2.5 * cos(th), m[2] + 2.5 * sin(th))
  data.frame(karyo = d$karyo[1], PC1 = xy[, 1], PC2 = xy[, 2])
}))
ell_lab <- ell %>% group_by(karyo) %>% summarise(x = mean(range(PC1)), y = ifelse(karyo[1] == "B/B", min(PC2), max(PC2)),
            vj = ifelse(karyo[1] == "B/B", 1.4, -0.4), .groups = "drop")
ell_layers <- list(axes0,
  geom_polygon(data = ell, aes(PC1, PC2, group = karyo), inherit.aes = FALSE,
               fill = NA, colour = "grey70", linewidth = 0.3),
  geom_text(data = ell_lab, aes(x, y, label = karyo, vjust = vj), inherit.aes = FALSE,
            colour = "grey45", size = 2.6))
gpp <- ggplot(pd, aes(PC1, PC2, colour = Country, fill = Country, shape = karyo)) +
  ell_layers + geom_point(size = 2.2, stroke = 0.7, alpha = 0.75) +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       title = "chr5 2-12 Mb: PCA of all samples", colour = "Population", fill = "Population",
       shape = "Karyotype") +
  scale_colour_manual(values = pop_cols) + scale_fill_manual(values = pop_cols) +
  scale_shape_manual(values = k_shapes) + theme_bw(base_size = 9) + no_minor
for (ext in "png") ggsave(file.path(acc_dir, paste0("block_pca_bypop.", ext)), gpp,
                                    width = 15, height = 10, units = "cm", dpi = 300)


# Accessory: block_pca_bypop with segments from each sample to its population centroid
cen0 <- pd %>% group_by(Country) %>% summarise(cPC1 = mean(PC1), cPC2 = mean(PC2), .groups = "drop")
gps <- gpp + geom_segment(data = dplyr::left_join(pd, cen0, by = "Country"),
                          inherit.aes = FALSE, mapping = aes(PC1, PC2, xend = cPC1, yend = cPC2, colour = Country),
                          linewidth = 0.3, alpha = 0.75)
gps$layers <- c(gps$layers[length(gps$layers)], gps$layers[-length(gps$layers)])  # segments underneath
for (ext in "png") ggsave(file.path(acc_dir, paste0("block_pca_bypop_centroids.", ext)), gps,
                                    width = 15, height = 10, units = "cm", dpi = 300)
# Sub-variant: one panel per population; all samples in light grey behind, the
# panel's population on top with segments to its PC1-PC2 centroid
cen <- pd %>% group_by(Country) %>% summarise(cPC1 = mean(PC1), cPC2 = mean(PC2), .groups = "drop")
pdc <- dplyr::left_join(pd, cen, by = "Country") %>% dplyr::mutate(Country = factor(Country, levels = names(pop_cols)))
bg <- dplyr::select(pd, -Country)
gpw <- ggplot(pdc, aes(PC1, PC2)) + ell_layers +
  geom_point(data = bg, aes(shape = karyo), colour = "grey85", fill = "grey85", size = 1.8, stroke = 0.6) +
  geom_segment(aes(xend = cPC1, yend = cPC2, colour = Country), linewidth = 0.3, alpha = 0.75) +
  geom_point(aes(colour = Country, fill = Country, shape = karyo), size = 2, stroke = 0.7, alpha = 0.75) +
  # strips tinted with the population colour; no title, no population legend (the strip names it)
  ggh4x::facet_wrap2(~ Country, strip = ggh4x::strip_themed(background_x = lapply(pop_cols[levels(pdc$Country)],
    function(cl) element_rect(fill = scales::alpha(cl, 0.3), colour = "grey40")))) +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), shape = "Karyotype") +
  scale_colour_manual(values = pop_cols, guide = "none") + scale_fill_manual(values = pop_cols, guide = "none") +
  scale_shape_manual(values = k_shapes) + theme_bw(base_size = 9) + no_minor +
  theme(legend.position = c(0.84, 0.25), legend.justification = c(0.5, 0.5))   # karyotype legend in the empty 6th slot
for (ext in c("png", "svg")) ggsave(file.path(res_dir, paste0("block_pca_bypop_panels.", ext)), gpw,
                                    width = 13.5, height = 10.5, units = "cm", dpi = 300, bg = "white", device = if (ext == "svg") svglite::svglite else NULL)
# --- local PCA along chr5 --------------------------------------------------------
# For each window of `win_snps` SNPs: |correlation| between the window's PC1 and
# the block PC1. Inside the inversion ~1; outside ~0. Breakpoints = where it drops.
starts <- seq(1, nrow(g) - win_snps + 1, by = win_snps / 2)
track <- do.call(rbind, lapply(starts, function(s) {
  i <- s:(s + win_snps - 1)
  pw <- try(pc_of(g[i, ]), silent = TRUE)
  if (inherits(pw, "try-error")) return(NULL)
  data.frame(start = pos[min(i)], end = pos[max(i)], mid = mean(pos[range(i)]),
             r_block = abs(cor(pw$x[, 1], meta$PC1)),
             r_het = abs(cor(pw$x[, 1], meta$het_block)))
}))
write.table(track, file.path(files_dir, "local_pc1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gt_tr <- ggplot(track, aes(mid / 1e6, r_block)) + geom_line() + geom_point(size = 0.6) +
  labs(x = "chr5 position (Mb)", y = "|cor(local PC1, block PC1)|",
       title = sprintf("Local PCA along chr5 (%d-SNP windows, 50%% overlap)", win_snps)) +
  coord_cartesian(ylim = c(0, 1)) + theme_bw(base_size = 9)
for (ext in "png") ggsave(file.path(acc_dir, paste0("local_pc1_track.", ext)), gt_tr,
                                    width = 18, height = 7, units = "cm", dpi = 300)
message("chr5_local_pca.R completed successfully")
