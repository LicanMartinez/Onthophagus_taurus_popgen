# tables_sampling_genes.R  Table S1 (sampling) and Table S6 (genes of the peak windows) of v2.6.
# Table S1: one row per collection site: range, deme (popmap_demes9, as BayPass and Table 2), site, n, latitude,
#   longitude. Sites come from the specimen sheet (config: samples_sites, sites_coords).
# Table S6: every gene model in each branch-peak window plus the literature-family genes adjacent to a window
#   (c2_windows_genes.tsv, written by pop_branches_demes10/scripts/branch_windows.R), with the abbreviation drawn in
#   Figure S9 (files/c2only/gene_abbrev.tsv) and whether the gene is labelled there (literature gene within the LD
#   half-decay distance of the window, as c2_zooms.R OT_ZOOM_COMBINED).
# Outputs: manuscript/Resubmission/assets/tables/TableS1_sampling.tsv, TableS6_peak_window_genes.tsv
#   Rscript manuscript/Resubmission/assets/scripts/tables_sampling_genes.R

source("manuscript/Resubmission/assets/scripts/_assets_config.R")

# --- Table S1 --------------------------------------------------------------------------------------------------------
pm <- read.table("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9.txt", col.names = c("id", "deme"))
deme_lab <- c(Spain = "Spain", France = "France", Italy = "Italy", Australia_West = "Western Australia",
              Australia_East = "Eastern New South Wales", Australia_Canberra = "Canberra", USA_Florida = "Florida",
              USA_east = "Atlantic coast", USA_midWest = "Midwest")
s <- samples_sites[samples_sites$id %in% pm$id, ]
s$deme <- deme_lab[pm$deme[match(s$id, pm$id)]]
sc <- sites_coords; names(sc) <- tolower(names(sc))
message("site sheet columns: ", paste(names(sc), collapse = ", "))
# specimen-sheet site names -> the names used in the manuscript (Methods); the one beetle labelled "Torino (IPLA) or
# Pianezza" is pooled with Torino (IPLA), as in v2.5 (Torino n = 10)
site_name <- c("Doñana, Sevilla" = "Doñana, Andalusia", "Teyran" = "Teyran, Occitanie",
  "Roverbella, MN" = "Mantova, Lombardy", "Torino (IPLA) or Pianezza" = "Torino, Piedmont", "Torino (IPLA)" = "Torino, Piedmont",
  "Mt. Cucco" = "Perugia, Umbria", "Manjimup" = "Manjimup, Western Australia", "Jerrabomberra, ACT" = "Jerrabomberra, Australian Capital Territory",
  "Wantagong, NSW" = "Wantagong, New South Wales", "Gerogery, NSW" = "Gerogery, New South Wales",
  "UF Santa Fe River Ranch" = "Alachua, Florida", "Warwick" = "Warwick, New York", "Piscataway National Park" = "Piscataway, Maryland",
  "Mapleview farm 27278" = "Hillsborough, North Carolina", "Goldsboro" = "Goldsboro, North Carolina", "Whitehall, Athens" = "Athens, Georgia",
  "Blackville" = "Blackville, South Carolina", "Adrian" = "Adrian, Michigan", "Morgantown" = "Morgantown, West Virginia",
  "Marble Hill Farm 47403" = "Bloomington, Indiana", "Murray" = "Murray, Kentucky", "Knoxville" = "Knoxville, Tennessee")
s$lat <- as.numeric(sc$lat[match(s$site, sc$site)]); s$lon <- as.numeric(sc$lon[match(s$site, sc$site)])
stopifnot(all(s$site %in% names(site_name)))
s$site <- unname(site_name[s$site])
tab1 <- aggregate(cbind(n = 1, latitude = lat, longitude = lon) ~ site + deme, s,
                  function(v) if (all(v == 1)) length(v) else mean(v))
tab1$latitude <- round(tab1$latitude, 3); tab1$longitude <- round(tab1$longitude, 3)
tab1$range <- ifelse(tab1$deme %in% c("Spain", "France", "Italy"), "Native",
                     ifelse(tab1$deme %in% deme_lab[4:6], "Australia", "North America"))
ord <- c("Spain", "France", "Italy", deme_lab[c("Australia_West", "Australia_Canberra", "Australia_East",
                                                 "USA_Florida", "USA_east", "USA_midWest")])
tab1 <- tab1[order(match(tab1$deme, ord), -tab1$latitude), c("range", "deme", "site", "n", "latitude", "longitude")]
stopifnot(sum(tab1$n) == 192, !anyNA(tab1$latitude))
save_tab(tab1, "TableS1_sampling")
print(tab1, row.names = FALSE)

# --- Table S6 --------------------------------------------------------------------------------------------------------
F <- "05_selection/scans/baypass/pop_branches_demes10/files/c2only"
g <- read.delim(file.path(F, "c2_windows_genes.tsv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
ab <- read.delim(file.path(F, "gene_abbrev.tsv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
ld_kb <- ifelse(g$lineage %in% c("zca_aus", "Australia"), 25, 50)
dist <- suppressWarnings(as.numeric(g$dist_kb))
g$family[is.na(g$family) | grepl("^UniRef", g$family)] <- ""
g$figure_S9_label <- ifelse(g$family != "" & !is.na(dist) & dist <= ld_kb & !grepl("b$", g$peak),
                            ifelse(g$gene %in% ab$gene, ab$abbrev[match(g$gene, ab$gene)], g$name), "")
# v2.10 (Lican 2026-10-26): only the annotated genes inside the windows of Table 3. Dropped: genes outside the window
# (dist > 0), the sub-windows A6b / N4b (their genes are already in A6 / N4), and models with no informative
# annotation (none, hypothetical / uncharacterized, domain-only names, bare database ids or fragments of them).
bad <- is.na(g$name) | g$name %in% c("", "NA") |
  grepl("hypothetical|uncharacteri[sz]ed|^DUF\\d+|^SFRICE_|^Enzymatic poly$|^AAA protein|^Endonuclease|^RNA binding protein \\(Fragment\\)|^Cellular nucleic acid-binding protein",
        g$name, ignore.case = TRUE) |
  grepl("^[A-Za-z0-9_/-]+(-type)? domain-containing protein( \\(Fragment\\))?$", g$name)
keep <- !bad & !is.na(dist) & dist == 0 & !grepl("b$", g$peak)
g <- g[keep, ]
tab6 <- data.frame(peak = g$peak, chromosome = g$chr, gene = sub("\\.t1$", "", g$gene), start = g$start, end = g$end,
                   annotation = g$name, literature_family_match = ifelse(g$family != "", "yes", ""),
                   literature_family = g$family, label_in_peak_zooms = g$figure_S9_label)
save_tab(tab6, "TableS6_peak_window_genes")
message(nrow(tab6), " annotated gene rows (", sum(bad), " models without informative annotation dropped); ",
        sum(tab6$literature_family_match == "yes"), " literature-family matches")
message("tables_sampling_genes.R completed successfully")
