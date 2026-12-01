# neutral_composite.R  Combined 2x2 PCA/map figure + intra-continental tables
# Inputs:  02_structure/intracont_usa/files/usa.rds
#          02_structure/intracont_australia/files/australia.rds
# Outputs: <assets>/pca_plots_maps_2x2_mac1R95.{pdf,svg}
#          <assets>/australia_summstatsTable_mac1R95.docx
#          <assets>/northamerica_summstatsTable_mac1R95.docx
#          02_structure/neutral_composite/files/neutral_composite.rds  (read by fig_pca_maps.R)
# Variant: OT_IC_SET=mac2R90 reads the "_mac2R90" panels of intracont_{usa,australia}.R and writes
#          pca_plots_maps_2x2_mac2R90.{pdf,svg,png} + tables with that tag (Figure 3 layout on the
#          within-range ADMIXTURE set); neutral_composite.rds is written only for the canonical set.

source("project_tools/config.R")

ic_set <- Sys.getenv("OT_IC_SET", "")
ic_tag <- if (ic_set == "") "" else paste0("_", ic_set)
set_lab <- if (ic_set == "") "mac1R95" else ic_set
usa_in <- file.path(dir_intracont_usa, paste0("usa", ic_tag, ".rds"))
aus_in <- file.path(dir_intracont_aus, paste0("australia", ic_tag, ".rds"))
for (f in c(usa_in, aus_in)) if (!file.exists(f)) stop("Missing input: ", f,
  "\nRun first: Rscript 02_structure/intracont_usa/scripts/intracont_usa.R and 02_structure/intracont_australia/scripts/intracont_australia.R")

usa <- readRDS(usa_in)
aus <- readRDS(aus_in)

usa_map <- usa$usa_map; usa_pca_plot <- usa$usa_pca_plot
usa_summstat_table <- usa$usa_summstat_table; summary_usa <- usa$summary_usa
australia_map <- aus$australia_map; aus_pca_plot <- aus$aus_pca_plot
Aus_summstat_table <- aus$Aus_summstat_table; summary_aus <- aus$summary_aus
pa_aus <- aus$pa_aus

# --- 2x2 composite figure ----------------------------------------------------
gg4 <-
  ggarrange(
    ggarrange(plotlist = list(australia_map, aus_pca_plot), widths = c(1.3, 1),
              ncol = 2, nrow = 1, common.legend = TRUE, labels = c("A", "B")),
    ggarrange(plotlist = list(usa_map, usa_pca_plot), widths = c(1.3, 1),
              ncol = 2, nrow = 1, common.legend = TRUE, labels = c("C", "D")),
    heights = c(1, 1.4), nrow = 2)

f_fig <- file.path(dir_neutral_composite_res, paste0("pca_plots_maps_2x2_", set_lab))
ggsave(paste0(f_fig, ".pdf"), device = "pdf", plot = gg4, units = "cm", width = 18, height = 20)
ggsave(paste0(f_fig, ".svg"), device = "svg", plot = gg4, units = "cm", width = 18, height = 20)
if (ic_set != "") ggsave(paste0(f_fig, ".png"), plot = gg4, units = "cm", width = 18, height = 20, dpi = 400, bg = "white")
message("Saved: ", f_fig, ".pdf")

# --- summary-statistics tables (gt) ------------------------------------------
agg_pa <- pa_aus$weighted.means %>%
  dplyr::mutate(Region = gsub("Australia_", "", subfacet)) %>%
  dplyr::select(Region, total_pa_corrected)

aus_df <- Aus_summstat_table %>%
  dplyr::left_join(agg_pa, by = "Region") %>%
  dplyr::rename(`Private R` = total_pa_corrected) %>%
  dplyr::mutate(across(c(Private, `Private R`, `Seg. sites`), ~ round(., 0))) %>%
  dplyr::mutate(across(c(`Av. PC1`, He, Fis, `Tajima's D`), ~ round(., 3))) %>%
  dplyr::select(Site, Region, Location, N, Lon, Lat, `Av. PC1`, Private, `Private R`,
                `Seg. sites`, He, Fis, `Tajima's D`)

aus_colors <- c("East" = "#E066FF", "Canberra" = "#C71585", "West" = "#68228A")
usa_colors <- c("East" = "#32CD32", "Florida" = "darkgreen", "Mid-West" = "#7FFF00")

aus_table <- aus_df %>%
  gt() %>%
  tab_header(title = "Australia") %>%
  data_color(columns = Region,
             colors = scales::col_factor(palette = aus_colors, domain = names(aus_colors))) %>%
  data_color(columns = 7:13,
             colors = scales::col_numeric(palette = c("white", "gray40"), domain = NULL)) %>%
  fmt_number(columns = c(Lon, Lat), decimals = 3) %>%
  fmt_number(columns = c(`Av. PC1`, He, Fis, `Tajima's D`), decimals = 3) %>%
  fmt_integer(columns = c(Private, `Private R`, `Seg. sites`)) %>%
  tab_footnote(footnote = "Private R: aggregated for sites 1 and 2 (East)",
               locations = cells_column_labels(columns = "Private R")) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_title()) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_column_labels()) %>%
  cols_align(align = "center", columns = everything()) %>%
  tab_options(table.font.size = 12, table.width = "100%", heading.title.font.size = 16)

usa_table <- usa_summstat_table %>%
  dplyr::mutate(across(c(Private, `Seg. sites`), ~ round(., 0))) %>%
  dplyr::mutate(across(c(`Av. PC1`, He, Fis, `Tajima's D`), ~ round(., 3))) %>%
  dplyr::select(Site, Region, Location, N, Lon, Lat, `Av. PC1`, Private,
                `Seg. sites`, He, Fis, `Tajima's D`) %>%
  gt() %>%
  tab_header(title = "North America") %>%
  data_color(columns = Region,
             colors = scales::col_factor(palette = usa_colors, domain = names(usa_colors))) %>%
  data_color(columns = 7:12,
             colors = scales::col_numeric(palette = c("white", "gray40"), domain = NULL)) %>%
  fmt_number(columns = c(`Av. PC1`, He, Fis, `Tajima's D`, Lon, Lat), decimals = 3) %>%
  fmt_integer(columns = c(Private, `Seg. sites`)) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_title()) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_column_labels()) %>%
  cols_align(align = "center", columns = everything()) %>%
  tab_options(table.font.size = 12, table.width = "100%", heading.title.font.size = 16)

gtsave(aus_table, file.path(dir_neutral_composite_res, paste0("australia_summstatsTable_", set_lab, ".docx")))
gtsave(usa_table, file.path(dir_neutral_composite_res, paste0("northamerica_summstatsTable_", set_lab, ".docx")))
message("Saved: ", file.path(dir_neutral_composite_res, paste0("australia_summstatsTable_", set_lab, ".docx")))
if (ic_set != "") { message("neutral_composite.R (", ic_set, ") completed successfully"); quit(save = "no") }
# --- persist panels + table data for the paper renderers ---------------------
out <- file.path(dir_neutral_composite, "neutral_composite.rds")
saveRDS(list(australia_map = australia_map, aus_pca_plot = aus_pca_plot,
             usa_map = usa_map, usa_pca_plot = usa_pca_plot,
             composite = gg4, aus_df = aus_df,
             usa_df = usa_summstat_table),
        out)
message("Saved: ", out)
message("neutral_composite.R completed successfully")
