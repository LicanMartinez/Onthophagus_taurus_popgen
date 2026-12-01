# subregion_popmap.R  Metapopulation popmap: each sample -> its KML sub-region
# Inputs:  config metadata (points = sample coordinates, subr = Subregions.kml polygons)
# Outputs: 00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_subcountries.txt
#          (tab-separated id <TAB> region; for external tools, not read by R)
# Split out of geo_maps.R in the 2026-10 reorganization: a terminal branch
# (01_samples) must not write into 00_shared, so the popmap is produced here.

source("project_tools/config.R")

# --- metapopulation popmap  -------------
sf::st_join(points, subr) %>%
  sf::st_drop_geometry() %>%
  dplyr::select(c("id", "Name")) %>%
  write.table(file = path_popmap_subcountries, sep = "\t",
              row.names = FALSE, col.names = FALSE, quote = FALSE)
message("Saved: ", path_popmap_subcountries)
message("subregion_popmap.R completed successfully")
