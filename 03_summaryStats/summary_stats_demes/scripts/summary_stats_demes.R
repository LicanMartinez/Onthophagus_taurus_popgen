# summary_stats_demes.R  Diversity and differentiation of the demes inside each invaded range (Table 2)
# Same estimators and SNP set as Table 1 (summary_stats_global.R + summary_stats_ci.R: snpR on the
# autosomal maf1 SNPs, block-bootstrap CIs over RAD loci), with the deme of popmap_demes9.txt as facet:
# Seg. sites, richness and private alleles: count_stats() rarefaction to the smallest deme of the range.
#   Australia: West, East, Canberra;  North America: Florida, Atlantic coast (USA_east), Midwest.
# Each range is analysed on its own samples, so private alleles are private among the three demes of
# that range and the pairwise Fst / Edwards distances form one 3 x 3 matrix per range.
# (The v2.5 Table S4 reported these statistics per site on the range-specific mac1 sets; site values
# of the Atlantic coast and Midwest were quoted as ranges in the text.)
#
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf01.rds
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9.txt
# Outputs: 03_summaryStats/summary_stats_demes/files/stats_table_demes.tsv   (one row per deme, CIs)
#          03_summaryStats/summary_stats_demes/files/pairwise_demes.tsv      (Fst and Edwards distance per pair)
# Run from the repo root Onthophagus/ (long: Tajima's D with par = FALSE; run detached):
#   Rscript 03_summaryStats/summary_stats_demes/scripts/summary_stats_demes.R

source("project_tools/config.R")
source("03_summaryStats/summary_stats_ci/scripts/bootstrap_ci_helpers.R")

out_dir <- "03_summaryStats/summary_stats_demes/files"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

snps <- readRDS(file.path(dir_snpr, "snps_maf01.rds"))
snps <- snps[which(snps@snp.meta$CHROM != x_chrom), ]       # autosomes, as Table 1
pm <- read.table("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9.txt",
                 col.names = c("sampID", "deme"))
deme_lab <- c(Australia_West = "West", Australia_East = "East", Australia_Canberra = "Canberra",
              USA_Florida = "Florida", USA_east = "Atlantic_coast", USA_midWest = "Midwest")
snps@sample.meta$deme <- unname(deme_lab[pm$deme[match(snps@sample.meta$sampID, pm$sampID)]])

one_range <- function(range, demes) {
  message("== ", range)
  o <- snps[, which(snps@sample.meta$deme %in% demes)]
  o <- o %>%
    calc_seg_sites(facets = "deme") %>%
    calc_he(facets = "deme") %>%
    calc_pi(facets = "deme") %>%
    calc_fis(facets = "deme", keep_components = TRUE) %>%
    calc_maf(facets = "deme") %>%
    calc_tajimas_d(facets = "deme", par = FALSE, global = TRUE) %>%
    calc_allelic_richness(facets = "deme") %>%
    calc_private(facets = "deme", rarefaction = TRUE) %>%
    calc_pairwise_fst(facets = "deme")
  o <- calc_genetic_distances(o, facets = "deme")

  wm <- o@weighted.means
  single <- wm %>%
    dplyr::filter(!grepl("~", subfacet), snp.subfacet == ".base", facet == "deme") %>%
    dplyr::select(deme = subfacet, seg_sites, he = weighted_mean_he, pi = weighted_mean_pi,
                  richness = weighted_mean_richness, private = total_pa_corrected,
                  fis = weighted_mean_fis, tajimas_d = global_D)
  n <- as.data.frame(table(deme = o@sample.meta$deme), responseName = "n")
  # Segregating sites, allelic richness and private alleles rarefied to the smallest deme at each SNP
  # (count_stats, ADZE-style, as the X columns of Table 1): demes differ 10 vs 18 and 10 vs 43-50 in n, and
  # the snpR total_pa_corrected / seg_sites are not rarefied to a common size (first run: Florida 0 private).
  a_snp <- get.snpR.stats(o, facets = "deme", stats = "maf")$single
  cs <- count_stats(data.frame(key = paste(a_snp$CHROM, a_snp$position), pop = a_snp$subfacet,
                               a = a_snp$min.count, n = a_snp$maj.count + a_snp$min.count))
  single <- single %>% dplyr::select(-seg_sites, -richness, -private) %>%
    dplyr::left_join(cs %>% dplyr::select(deme = Population, seg_sites = `Seg. Sites`, richness = Richness, private = Private), by = "deme")
  # block-bootstrap CIs on He, pi, Fis (as summary_stats_ci.R)
  st <- get.snpR.stats(o, facets = "deme", stats = c("he", "pi", "fis", "maf"))$single
  st$block <- locus_of(st[[intersect(c("ID", "snp_id", ".snp.id"), names(st))[1]]])
  st$w_n <- (st$maj.count + st$min.count) / 2
  st$den <- st$var_comp_b + st$var_comp_c
  ci <- do.call(rbind, lapply(demes, function(d) { x <- st[st$subfacet == d, ]
    he <- block_bootstrap_ci(x, "he", "block", "w_n"); pi <- block_bootstrap_ci(x, "pi", "block", "w_n")
    fi <- block_bootstrap_ratio_ci(x, "var_comp_c", "den", "nk", "block")
    data.frame(deme = d, he_boot = he[["mean"]], he_lo = he[["lwr"]], he_hi = he[["upr"]],
               pi_boot = pi[["mean"]], pi_lo = pi[["lwr"]], pi_hi = pi[["upr"]],
               fis_boot = fi[["mean"]], fis_lo = fi[["lwr"]], fis_hi = fi[["upr"]]) }))
  tab <- n %>% dplyr::inner_join(single, by = "deme") %>% dplyr::inner_join(ci, by = "deme")
  # the interval must bracket the estimator it is printed next to (summary_stats_ci.R rule)
  rel <- with(tab, abs(c(he_boot - he, pi_boot - pi, fis_boot - fis)) / pmax(abs(c(he, pi, fis)), 1e-12))
  if (any(rel > 0.01)) { print(tab); stop("bootstrap point estimates do not reproduce snpR (", range, ")") }
  tab$range <- range
  tab <- tab[match(demes, tab$deme), ]

  fst <- wm %>% dplyr::filter(grepl("~", subfacet), facet == "deme") %>%
    dplyr::select(subfacet, fst = mean_fst) %>% tidyr::separate(subfacet, c("pop1", "pop2"), "~")
  dst <- get.snpR.stats(o, facets = "deme", stats = "genetic_distance")$deme$.base
  message("distance methods returned: ", paste(names(dst), collapse = ", "))
  ed <- as.matrix(dst$Edwards)
  fst$edwards <- mapply(function(a, b) ed[a, b], fst$pop1, fst$pop2)
  fst$range <- range
  list(tab = tab, pair = fst)
}

res <- list(one_range("Australia", c("West", "East", "Canberra")),
            one_range("North America", c("Florida", "Atlantic_coast", "Midwest")))
tab  <- do.call(rbind, lapply(res, `[[`, "tab")); tab$deme <- sub("_", " ", tab$deme)   # snpR facet levels cannot hold spaces
pair <- do.call(rbind, lapply(res, `[[`, "pair")); pair$pop1 <- sub("_", " ", pair$pop1); pair$pop2 <- sub("_", " ", pair$pop2)
write.table(tab,  file.path(out_dir, "stats_table_demes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pair, file.path(out_dir, "pairwise_demes.tsv"),    sep = "\t", quote = FALSE, row.names = FALSE)
print(tab); print(pair)
message("summary_stats_demes.R completed successfully")
