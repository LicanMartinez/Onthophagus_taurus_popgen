# geo_maps.R  Base maps + hexagonal sample layouts for the map panels
# Inputs:  rnaturalearth (downloaded), config metadata (full_sites, points_subr)
# Outputs: 01_samples/geo_maps/files/maps.rds   (us_map, oc_map, it_map, hex_points,
#                                             centroids_ls, hex_ceontriods_na)
# Notes:   the hexagonal point sampling is stochastic; params$seed_hex makes it
#          reproducible. This is a heavy/network step  cache once, reuse.

source("project_tools/config.R")

set.seed(params$seed_hex)

# --- base maps ---------------------------------------------------------------
us_map <- rnaturalearth::ne_states(country = c("United States of America", "Canada"),
                                   returnclass = "sf")
oc_map <- rnaturalearth::ne_countries(continent = "Oceania", scale = "large",
                                      returnclass = "sf")
it_map <- rnaturalearth::ne_countries(continent = "Europe", scale = "large",
                                      returnclass = "sf")

# --- per-sample hex centroids (manual nudges for legibility) -----------------
hex_ceontriods <-
  full_sites %>%
  dplyr::count(site, lon, lat) %>%
  dplyr::left_join(points_subr %>% dplyr::select(-1) %>% unique()) %>%
  dplyr::mutate(lat = as.numeric(lat), lon = as.numeric(lon)) %>%
  dplyr::mutate(lat = ifelse(site == "Torino (IPLA) or Pianezza", lat + 0.5, lat),
                lon = ifelse(site == "Torino (IPLA) or Pianezza", lon - 0.5, lon)) %>%
  dplyr::mutate(lat = ifelse(site == "Torino (IPLA)", lat - 2, lat),
                lon = ifelse(site == "Torino (IPLA)", lon - 0, lon)) %>%
  dplyr::mutate(lon = ifelse(site == "Whitehall, Athens", lon - 1.5, lon),
                lat = ifelse(site == "Whitehall, Athens", lat - 1.5, lat)) %>%
  dplyr::mutate(lon = ifelse(site == "Goldsboro", lon + 1.5, lon),
                lat = ifelse(site == "Goldsboro", lat - 1.5, lat)) %>%
  dplyr::mutate(lon = ifelse(site == "Mt. Cucco", lon + 1, lon),
                lat = ifelse(site == "Mt. Cucco", lat - 1.5, lat)) %>%
  dplyr::mutate(lon = ifelse(site == "Wantagong, NSW", lon + 1, lon),
                lat = ifelse(site == "Wantagong, NSW", lat - 2.3, lat)) %>%
  dplyr::mutate(lon = ifelse(site == "Gerogery, NSW", lon - 3, lon),
                lat = ifelse(site == "Gerogery, NSW", lat + 0, lat)) %>%
  dplyr::mutate(lon = ifelse(site == "Jerrabomberra, ACT", lon + 1.1, lon),
                lat = ifelse(site == "Jerrabomberra, ACT", lat + 4, lat)) %>%
  dplyr::mutate(lon = ifelse(site == "Manjimup", lon + 1.5, lon),
                lat = ifelse(site == "Manjimup", lat + 0, lat)) %>%
  sf::st_as_sf(coords = c("lon", "lat"), crs = sf::st_crs(it_map)) %>%
  dplyr::mutate(continent = ifelse(stringr::str_detect(Name, "USA"), "North America",
                            ifelse(stringr::str_detect(Name, "Australia"), "Australia", "Europe")))

centroids_ls <-
  hex_ceontriods %>% dplyr::group_split(continent, .keep = TRUE) %>%
  `names<-`(hex_ceontriods$continent %>% as.factor() %>% levels())

crs_transformations_vector <-
  c("+proj=utm +zone=53",   # australia
    "+proj=utm +zone=31",   # europe
    "+proj=utm +zone=16") %>% # usa
  `names<-`(hex_ceontriods$continent %>% as.factor() %>% levels())

sampler_hex <- function(x) {
  switch.i <- TRUE
  for (i in 1:1000) {
    if (switch.i) {
      y <- sf::st_sample(x = x, size = x$n, type = "hexagonal") %>% sf::st_as_sf()
      switch.i <- nrow(y) != x$n
    }
  }
  return(y)
}

hex_points_ls <- list()
for (p in seq_along(centroids_ls)) {
  hex_c <- centroids_ls[[p]] %>% sf::st_transform(crs = crs_transformations_vector[p])
  dist_buff <- if (names(centroids_ls)[p] == "Australia") 70000 else 40000
  hex_polygons <- sf::st_buffer(hex_c, dist = dist_buff * sqrt(hex_c$n))
  hex_polygons.ls <- hex_polygons %>% split(hex_polygons$site)

  hex_points.ls <- list()
  for (i in seq_along(hex_polygons.ls)) {
    y <- sampler_hex(x = hex_polygons.ls[[i]])
    y$site <- hex_polygons.ls[[i]]$site
    y$n    <- hex_polygons.ls[[i]]$n
    y$Name <- hex_polygons.ls[[i]]$Name
    hex_points.ls[[i]] <- y
  }
  hex_points_ls[[p]] <-
    hex_points.ls %>% dplyr::bind_rows() %>%
    sf::st_transform(crs = "+proj=longlat +datum=WGS84") %>%
    dplyr::mutate(continent = centroids_ls[[p]]$continent[1])
}
hex_points <- hex_points_ls %>% dplyr::bind_rows() %>% dplyr::arrange(site)

# NOTE: after the loop `hex_ceontriods` (used by module 07 for the USA centroid
# labels) is left as the last-iteration North-America copy in UTM zone 16, exactly
# as in OT_popgen_4. Save it under an explicit name.
hex_ceontriods_na <- centroids_ls[["North America"]] %>%
  sf::st_transform(crs = crs_transformations_vector[["North America"]])

out <- file.path(dir_geo_maps, "maps.rds")
saveRDS(list(us_map = us_map, oc_map = oc_map, it_map = it_map,
             hex_points = hex_points, centroids_ls = centroids_ls,
             hex_ceontriods_na = hex_ceontriods_na), out)
message("Saved: ", out)
message("geo_maps.R completed successfully")
