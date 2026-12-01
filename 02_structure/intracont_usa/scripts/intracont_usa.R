# intracont_usa.R  Intra-continental North America: summaries + PCA + map
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_usa.rds
#          01_samples/geo_maps/files/maps.rds
#          config: samples_coords, sites_coords
# Outputs: 02_structure/intracont_usa/files/summary_Stats_mac1_R95_USA.tsv
#          02_structure/intracont_usa/files/usa.rds  (summary_usa, usa_summstat_table,
#                                                usa_map, usa_pca_plot, pca_scores)
# Variant: OT_IC_SET=mac2R90 reads the per-range mac2 R90 single-SNP run
#          (populations_mac2_R90_single_usa103, the within-range ADMIXTURE set) and tags every output "_mac2R90";
#          unset = the canonical mac1 R95 set of Figure 3.

source("project_tools/config.R")

ic_set <- Sys.getenv("OT_IC_SET", "")
ic_tag <- if (ic_set == "") "" else paste0("_", ic_set)
snp_in <- if (ic_set == "mac2R90")
  "00_shared_preProcessingAndAnalysis/02_populations/populations_mac2_R90_single_usa103/populations.snps.vcf" else
  file.path(dir_snpr, "snps_usa.rds")
maps_in <- file.path(dir_geo_maps, "maps.rds")
for (f in c(snp_in, maps_in)) if (!file.exists(f)) stop("Missing input: ", f,
  "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R and 01_samples/geo_maps/scripts/geo_maps.R")

maps <- readRDS(maps_in)
us_map <- maps$us_map
hex_points <- maps$hex_points
hex_ceontriods <- maps$hex_ceontriods_na

ot_snps <- if (ic_set == "") readRDS(snp_in) else import_snps(snp_in)
ot_snps@sample.meta <-
  ot_snps@sample.meta %>%
  dplyr::left_join(samples_coords %>% dplyr::select(X, Y, sampID)) %>%
  dplyr::mutate(site = gsub(" ", "_", site))
usa_snps <- ot_snps[, ot_snps@sample.meta$Continent == "North America"]

# --- per-site summary statistics (sites with n >= 9) -------------------------
selected_sites_n10 <-
  usa_snps@sample.meta %>% dplyr::count(site) %>% dplyr::filter(n >= 9)

usa_snps2 <- usa_snps[, usa_snps@sample.meta$site %in% selected_sites_n10$site]

# PC signs are arbitrary: orient PC1 so Florida is positive, as in Figure 3 (site numbering and regions below
# rank sites by PC1 and assume Florida first).
orient_pc1 <- function(p) {
  if (mean(p$data$pca$PC1[p$data$pca$Name == "USA_Florida"]) < 0) p$data$pca$PC1 <- -p$data$pca$PC1
  p
}
ot_pca_usa2 <- orient_pc1(plot_clusters(usa_snps2))

sites_by_pc1 <-
  ot_pca_usa2$data$pca %>%
  dplyr::group_by(site) %>%
  dplyr::summarise(pc1_mean = mean(PC1)) %>%
  dplyr::arrange(-pc1_mean) %>%
  dplyr::left_join(sites_coords %>% dplyr::mutate(site = gsub(" ", "_", site)))

# D6 (2026-10-13): per-site stats on AUTOSOMES only. The X (chr8) is hemizygous in
# males and sites differ in sex ratio, so a diploid X would bias sites against each
# other; with ~5 females/site an X-specific per-site estimate is not worth having.
# The X is reported at the country level in summary_stats_global.R. PCA/maps keep it.
usa_snps2 <- usa_snps2[which(usa_snps2@snp.meta$CHROM != x_chrom), ] %>%
  calc_private(facets = "site", rarefaction = FALSE) %>%
  calc_he(facets = "site") %>%
  calc_pi(facets = "site") %>%
  calc_seg_sites(facets = "site", rarefaction = FALSE) %>%
  calc_fis(facets = "site") %>%
  calc_tajimas_d(facets = "site", par = FALSE, global = TRUE)

summary_usa <-
  usa_snps2@weighted.means %>%
  dplyr::filter(!grepl("~", subfacet), facet == "site") %>%
  dplyr::select(site = subfacet, Private = total_pa_uncorrected, He = weighted_mean_he,
                Pi = weighted_mean_pi, `Seg. sites` = global_num_seg,
                Fis = weighted_mean_fis, `Tajima's D` = global_D) %>%
  dplyr::left_join(sites_by_pc1) %>%
  dplyr::arrange(-pc1_mean) %>%
  dplyr::mutate(Site = 1:nrow(.), Location = gsub("_", " ", site)) %>%
  dplyr::mutate(Region = ifelse(Site %in% 6:10, "Mid-West", ifelse(Site == 1, "Florida", "East"))) %>%
  dplyr::left_join(selected_sites_n10)

usa_summstat_table <-
  summary_usa %>%
  dplyr::select(Site, Location, N = n, Lon = lon, Lat = lat, Region, `Av. PC1` = pc1_mean,
                Private, `Seg. sites`, He, Fis, `Tajima's D`)

tsv_out <- file.path(dir_intracont_usa, if (ic_set == "") "summary_Stats_mac1_R95_USA.tsv" else paste0("summary_Stats_", ic_set, "_USA.tsv"))
write.table(usa_summstat_table, tsv_out, sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved: ", tsv_out)

# --- PCA (all USA samples) + map + PCA plot ----------------------------------
ot_pca_usa <- usa_snps %>% plot_clusters() %>% orient_pc1()

# Site labels (left of each hexagon cluster) + one segment from every label to the
# geographic centroid of its region (mean site lon/lat), so the sites pooled into
# Mid-West / East / Florida read as groups on the map (thesis Fig. 1.3, 2026-10-20).
usa_labels <-
  summary_usa %>%
  dplyr::select(site, pc1_mean, Region, lon, lat) %>%
  dplyr::left_join(hex_ceontriods %>% sf::st_transform(crs = 4326) %>%
                     sf::st_coordinates() %>% as.data.frame() %>%
                     dplyr::mutate(site = gsub(" ", "_", hex_ceontriods$site))) %>%
  dplyr::mutate(pop = 1:nrow(.),
                lon = as.numeric(lon), lat = as.numeric(lat),
                Region = factor(Region, levels = c("Mid-West", "East", "Florida"))) %>%
  dplyr::group_by(Region) %>%
  dplyr::mutate(reg_x = mean(lon), reg_y = mean(lat)) %>%
  dplyr::ungroup()

# Sites with too few samples for their own statistics (Blackville SC n = 2, Piscataway MD n = 1) are still
# pooled into the Atlantic-coast deme: one segment from the East centroid to each of their hexagon clusters.
east_c <- usa_labels %>% dplyr::filter(Region == "East") %>% dplyr::distinct(reg_x, reg_y)
small_sites <- hex_ceontriods %>% sf::st_transform(crs = 4326) %>% sf::st_coordinates() %>% as.data.frame() %>%
  dplyr::mutate(site = gsub(" ", "_", hex_ceontriods$site)) %>%
  dplyr::filter(site %in% usa_snps@sample.meta$site, !site %in% selected_sites_n10$site) %>%
  dplyr::mutate(reg_x = east_c$reg_x, reg_y = east_c$reg_y, Region = factor("East", levels = levels(usa_labels$Region)))
message("small sites joined to the East centroid: ", paste(small_sites$site, collapse = ", "))

usa_map <-
  ot_pca_usa$data$pca %>%
  dplyr::arrange(site) %>%
  cbind(hex_points %>% dplyr::filter(continent == "North America") %>% dplyr::arrange(site) %>%
          dplyr::select(hex_p = x),
        sf::st_coordinates(hex_points %>% dplyr::filter(continent == "North America")) %>%
          as.data.frame() %>% `names<-`(c("hex_x", "hex_y"))) %>%
  dplyr::left_join(sites_coords %>% dplyr::mutate(site = gsub(" ", "_", site),
                                                  lon = as.numeric(lon), lat = as.numeric(lat))) %>%
  dplyr::rename(`PC1 (North America)` = PC1, PC2_usa = PC2) %>%
  ggplot() +
  theme_bw() +
  geom_sf(data = us_map, fill = "grey95", col = "grey30") +
  geom_segment(aes(x = lon, y = lat, xend = hex_x, yend = hex_y)) +
  # label -> region centroid segments drawn before the samples so they pass under them
  geom_segment(data = usa_labels, aes(x = X, y = Y, xend = reg_x, yend = reg_y, col = Region),
               linewidth = 0.9, show.legend = FALSE) +
  geom_segment(data = small_sites, aes(x = X, y = Y, xend = reg_x, yend = reg_y, col = Region),
               linewidth = 0.6, show.legend = FALSE) +
  geom_sf(aes(fill = `PC1 (North America)`, geometry = hex_p), show.legend = TRUE,
          pch = 21, size = 3.8, alpha = 1) +
  scale_fill_viridis_c(option = "F", guide = guide_colorbar(order = 1, title.position = "top")) +
  new_scale_fill() +
  geom_point(data = usa_labels %>% dplyr::distinct(Region, reg_x, reg_y),
             aes(reg_x, reg_y, fill = Region), pch = 23, size = 3.5) +
  scale_fill_manual(values = usa_region_cols,
                    guide = guide_legend(order = 2, title.position = "top")) +
  scale_color_manual(values = usa_region_cols, guide = "none") +
  xlim(-91, -72) + ylim(28, 43) +
  theme(panel.background = element_rect(fill = "white"), panel.grid = element_blank(),
        legend.position = "top") +
  labs(x = NULL, y = NULL)

usa_pca_plot <-
  ot_pca_usa$data$pca %>%
  dplyr::mutate(Name = factor(gsub("USA_", "", Name) %>% gsub("east", "East", .) %>%
                                gsub("midWest", "Mid-West", .),
                              levels = c("Florida", "East", "Mid-West"))) %>%
  dplyr::rename(PC1_usa = PC1, PC2_usa = PC2) %>%
  dplyr::group_by(Name) %>%
  dplyr::mutate(c1 = mean(PC1_usa), c2 = mean(PC2_usa)) %>%
  dplyr::ungroup() %>%
  ggplot(aes(PC1_usa, PC2_usa, fill = Name)) +
  theme_bw() +
  scale_x_reverse() +
  # 95% ellipse per region + star: segment from each sample to its region centroid
  stat_ellipse(aes(col = Name), linewidth = 0.5, show.legend = FALSE) +
  geom_segment(aes(xend = c1, yend = c2, col = Name), linewidth = 0.3, alpha = 0.7,
               show.legend = FALSE) +
  geom_point(pch = 21, alpha = 0.8, size = 2) +
  # Named by the display labels set above (the old names came from the pre-rename
  # USA_* levels and only matched by position).
  scale_fill_manual(values = usa_region_cols) +
  scale_color_manual(values = usa_region_cols) +
  labs(fill = NULL,
       x = bquote(PC1[NorthAmerica] ~ "(" * .(round(ot_pca_usa$pca_loadings[1], 2)) * "%)"),
       y = bquote(PC2[NorthAmerica] ~ "(" * .(round(ot_pca_usa$pca_loadings[2], 2)) * "%)")) +
  guides(fill = guide_legend(override.aes = list(size = 3))) +
  theme(legend.position = "top", legend.direction = "horizontal")

# Standalone panels (neutral_composite.R assembles them into the 2x2 figure).
for (ext in c("png", "pdf")) ggsave(file.path(dir_intracont_usa_res, paste0("usa_map", ic_tag, ".", ext)), usa_map, width = 6, height = 5, bg = "white")
for (ext in c("png", "pdf")) ggsave(file.path(dir_intracont_usa_res, paste0("usa_pca", ic_tag, ".", ext)), usa_pca_plot, width = 6, height = 5, bg = "white")

out <- file.path(dir_intracont_usa, paste0("usa", ic_tag, ".rds"))
saveRDS(list(summary_usa = summary_usa, usa_summstat_table = usa_summstat_table,
             usa_map = usa_map, usa_pca_plot = usa_pca_plot,
             pca_scores = ot_pca_usa$data$pca %>% dplyr::select(sampID, site, Name, PC1, PC2)), out)
message("Saved: ", out)
message("intracont_usa.R completed successfully")
