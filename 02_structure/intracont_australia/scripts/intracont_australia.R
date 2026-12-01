# intracont_australia.R  Intra-continental Australia: summaries + PCA + map
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_aus.rds
#          01_samples/geo_maps/files/maps.rds
#          config: samples_coords, sites_coords
# Outputs: 02_structure/intracont_australia/files/australia<tag>.rds
#            (summary_aus, Aus_summstat_table, australia_map, aus_pca_plot, pa_aus, pca_scores)
# Variant: OT_IC_SET=mac2R90 reads the per-range mac2 R90 single-SNP run
#          (populations_mac2_R90_single_aus38, the within-range ADMIXTURE set) and tags every output "_mac2R90";
#          unset = the canonical mac1 R95 set of Figure 3.

source("project_tools/config.R")

ic_set <- Sys.getenv("OT_IC_SET", "")
ic_tag <- if (ic_set == "") "" else paste0("_", ic_set)
snp_in <- if (ic_set == "mac2R90")
  "00_shared_preProcessingAndAnalysis/02_populations/populations_mac2_R90_single_aus38/populations.snps.vcf" else
  file.path(dir_snpr, "snps_aus.rds")
maps_in <- file.path(dir_geo_maps, "maps.rds")
for (f in c(snp_in, maps_in)) if (!file.exists(f)) stop("Missing input: ", f,
  "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R and 01_samples/geo_maps/scripts/geo_maps.R")

maps <- readRDS(maps_in)
oc_map <- maps$oc_map
hex_points <- maps$hex_points
centroids_ls <- maps$centroids_ls

ot_snps <- if (ic_set == "") readRDS(snp_in) else import_snps(snp_in)
ot_snps@sample.meta <-
  ot_snps@sample.meta %>%
  dplyr::left_join(samples_coords %>% dplyr::select(X, Y, sampID)) %>%
  dplyr::mutate(site = gsub(" ", "_", site))
aus_snps <- ot_snps[, ot_snps@sample.meta$Continent == "Australia"]

selected_sites <- aus_snps@sample.meta %>% dplyr::count(site)
aus_snps2 <- aus_snps[, aus_snps@sample.meta$site %in% selected_sites$site]

# PC signs are arbitrary: orient PC1 so West is negative, as in Figure 3 (site numbering and regions below
# rank sites by PC1 and assume West last).
ot_pca_aus2 <- plot_clusters(aus_snps2)
if (mean(ot_pca_aus2$data$pca$PC1[ot_pca_aus2$data$pca$Name == "Australia_West"]) > 0)
  ot_pca_aus2$data$pca$PC1 <- -ot_pca_aus2$data$pca$PC1

sites_by_pc1 <-
  ot_pca_aus2$data$pca %>%
  dplyr::group_by(site) %>%
  dplyr::summarise(pc1_mean = mean(PC1)) %>%
  dplyr::arrange(-pc1_mean) %>%
  dplyr::left_join(sites_coords %>% dplyr::mutate(site = gsub(" ", "_", site)))

# D6 (2026-10-13): per-site stats on AUTOSOMES only. The X (chr8) is hemizygous in
# males and sites differ in sex ratio, so a diploid X would bias sites against each
# other; with ~5 females/site an X-specific per-site estimate is not worth having.
# The X is reported at the country level in summary_stats_global.R. PCA/maps keep it.
aus_snps2 <- aus_snps2[which(aus_snps2@snp.meta$CHROM != x_chrom), ] %>%
  calc_private(facets = "site", rarefaction = TRUE) %>%
  calc_he(facets = "site") %>%
  calc_pi(facets = "site") %>%
  calc_seg_sites(facets = "site", rarefaction = TRUE) %>%
  calc_fis(facets = "site") %>%
  calc_tajimas_d(facets = "site", par = FALSE, global = TRUE)

summary_aus <-
  aus_snps2@weighted.means %>%
  dplyr::filter(facet == "site") %>%
  dplyr::select(site = subfacet, Private = total_pa_corrected, He = weighted_mean_he,
                Pi = weighted_mean_pi, `Seg. sites` = seg_sites,
                Fis = weighted_mean_fis, `Tajima's D` = global_D) %>%
  dplyr::left_join(sites_by_pc1) %>%
  dplyr::arrange(-pc1_mean) %>%
  dplyr::mutate(Site = 1:nrow(.), Location = gsub("_", " ", site)) %>%
  dplyr::mutate(Region = ifelse(Site == 4, "West", ifelse(Site == 3, "Canberra", "East"))) %>%
  dplyr::left_join(selected_sites)

Aus_summstat_table <-
  summary_aus %>%
  dplyr::mutate(Site = 1:nrow(.)) %>%
  dplyr::select(Site, Location, N = n, Lon = lon, Lat = lat, Region,
                `Av. PC1` = pc1_mean, Private, `Seg. sites`, He, Fis, `Tajima's D`)

aus_snps2 <- aus_snps2 %>% calc_private(facets = "Name", rarefaction = TRUE)
pa_aus <- get.snpR.stats(aus_snps2, "Name", "private")

# --- map + PCA plot ----------------------------------------------------------
# Site labels + one segment from every label to the geographic centroid of its
# region (mean site lon/lat), as in intracont_usa.R (thesis Fig. 1.3, 2026-10-20).
aus_labels <-
  summary_aus %>%
  dplyr::select(site, pc1_mean, Region, lon, lat) %>%
  dplyr::left_join(centroids_ls$Australia %>%
                     sf::st_coordinates() %>% as.data.frame() %>%
                     dplyr::mutate(site = gsub(" ", "_", centroids_ls$Australia$site))) %>%
  dplyr::mutate(pop = 1:nrow(.),
                lon = as.numeric(lon), lat = as.numeric(lat),
                Region = factor(Region, levels = c("West", "Canberra", "East"))) %>%
  dplyr::group_by(Region) %>%
  dplyr::mutate(reg_x = mean(lon), reg_y = mean(lat)) %>%
  dplyr::ungroup()

australia_map <-
  ot_pca_aus2$data$pca %>%
  dplyr::arrange(site) %>%
  cbind(hex_points %>% dplyr::filter(continent == "Australia") %>% dplyr::arrange(site) %>%
          dplyr::select(hex_p = x),
        sf::st_coordinates(hex_points %>% dplyr::filter(continent == "Australia")) %>%
          as.data.frame() %>% `names<-`(c("hex_x", "hex_y"))) %>%
  dplyr::left_join(sites_coords %>% dplyr::mutate(site = gsub(" ", "_", site),
                                                  lon = as.numeric(lon), lat = as.numeric(lat))) %>%
  dplyr::rename(`PC1 (Australia)` = PC1, PC2_australia = PC2) %>%
  ggplot() +
  theme_bw() +
  geom_sf(data = oc_map, fill = "grey95", col = "grey30") +
  geom_segment(aes(x = lon, y = lat, xend = hex_x, yend = hex_y)) +
  # label -> region centroid segments drawn before the samples so they pass under them
  geom_segment(data = aus_labels, aes(x = X, y = Y, xend = reg_x, yend = reg_y, col = Region),
               linewidth = 0.9, show.legend = FALSE) +
  geom_sf(aes(fill = `PC1 (Australia)`, geometry = hex_p), show.legend = TRUE,
          pch = 21, size = 3.7, alpha = 1) +
  scale_fill_viridis_c(option = "F", guide = guide_colorbar(order = 1, title.position = "top")) +
  new_scale_fill() +
  geom_point(data = aus_labels %>% dplyr::distinct(Region, reg_x, reg_y),
             aes(reg_x, reg_y, fill = Region), pch = 23, size = 3.5) +
  scale_fill_manual(values = aus_region_cols,
                    guide = guide_legend(order = 2, title.position = "top")) +
  scale_color_manual(values = aus_region_cols, guide = "none") +
  xlim(114, 153) + ylim(-44, -24) +
  theme(panel.background = element_rect(fill = "white"), panel.grid = element_blank(),
        legend.position = "top") +
  labs(x = NULL, y = NULL)

aus_pca_plot <-
  ot_pca_aus2$data$pca %>%
  dplyr::mutate(Name = factor(gsub("Australia_", "", Name),
                              levels = c("West", "Canberra", "East"))) %>%
  dplyr::rename(PC1_australia = PC1, PC2_australia = PC2) %>%
  dplyr::group_by(Name) %>%
  dplyr::mutate(c1 = mean(PC1_australia), c2 = mean(PC2_australia)) %>%
  dplyr::ungroup() %>%
  ggplot(aes(PC1_australia, PC2_australia, fill = Name)) +
  theme_bw() +
  # 95% ellipse per region + star: segment from each sample to its region centroid
  stat_ellipse(aes(col = Name), linewidth = 0.5, show.legend = FALSE) +
  geom_segment(aes(xend = c1, yend = c2, col = Name), linewidth = 0.3, alpha = 0.7,
               show.legend = FALSE) +
  geom_point(aes(PC1_australia, PC2_australia, fill = Name), pch = 21, alpha = 0.8, size = 2) +
  scale_fill_manual(values = aus_region_cols) +
  scale_color_manual(values = aus_region_cols) +
  labs(fill = NULL,
       x = bquote(PC1[Australia] ~ "(" * .(round(ot_pca_aus2$pca_loadings[1], 2)) * "%)"),
       y = bquote(PC2[Australia] ~ "(" * .(round(ot_pca_aus2$pca_loadings[2], 2)) * "%)")) +
  guides(fill = guide_legend(override.aes = list(size = 3))) +
  theme(legend.position = "top", legend.direction = "horizontal")

# Standalone panels (neutral_composite.R assembles them into the 2x2 figure).
for (ext in c("png", "pdf")) ggsave(file.path(dir_intracont_aus_res, paste0("australia_map", ic_tag, ".", ext)), australia_map, width = 6, height = 5, bg = "white")
for (ext in c("png", "pdf")) ggsave(file.path(dir_intracont_aus_res, paste0("australia_pca", ic_tag, ".", ext)), aus_pca_plot, width = 6, height = 5, bg = "white")

out <- file.path(dir_intracont_aus, paste0("australia", ic_tag, ".rds"))
saveRDS(list(summary_aus = summary_aus, Aus_summstat_table = Aus_summstat_table,
             australia_map = australia_map, aus_pca_plot = aus_pca_plot, pa_aus = pa_aus,
             pca_scores = ot_pca_aus2$data$pca %>% dplyr::select(sampID, site, Name, PC1, PC2)), out)
message("Saved: ", out)
message("intracont_australia.R completed successfully")
