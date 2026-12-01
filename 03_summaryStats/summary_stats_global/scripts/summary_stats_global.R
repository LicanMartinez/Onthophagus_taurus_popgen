# summary_stats_global.R  Per-population summary stats + pairwise Fst/distance
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf01.rds
# Outputs: 03_summaryStats/summary_stats_global/files/stats_table_maf01.tsv
#          <assets>/Global_summstats_table_maf01.docx
#          03_summaryStats/summary_stats_global/files/summstats.rds
#          03_summaryStats/summary_stats_global/files/stats_table_maf01_AX.tsv  (D6: autosomes / X / genome)
#          03_summaryStats/summary_stats_global/files/x_counts_maf01.rds        (D6: X allele counts, haploid males)
#
# D6 (admin_docs/PLAN.md, 2026-10-13): the X is chr8 and males are hemizygous.
# Until 2026-10-13 every statistic here treated chr8 as diploid in all samples.
# Now:
#   - Table 1 (stats_table_maf01.tsv, the .docx) = AUTOSOMES only (snpR, chr8 out),
#     including pairwise Fst and Edwards distance.
#   - The X is computed apart: allele-count stats (pi, He, seg. sites, Watterson
#     theta / Tajima's D, private alleles, richness) from x_allele_counts()
#     (females 2 copies, males 1, male het calls missing); Fis from snpR on the
#     X restricted to FEMALES.
#   - stats_table_maf01_AX.tsv reports autosomes, X and genome-wide (SNP-weighted
#     combination) side by side. Ne_X ~ 3/4 Ne_A, so lower X diversity is expected.

source("project_tools/config.R")

snp_in <- file.path(dir_snpr, "snps_maf01.rds")
if (!file.exists(snp_in)) stop("Missing input: ", snp_in,
  "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R")
snps_maf01 <- readRDS(snp_in)
is_x <- snps_maf01@snp.meta$CHROM == x_chrom
message("D6: ", sum(is_x), " of ", length(is_x), " maf1 SNPs on the X (", x_chrom, ")")

# --- single-population statistics (autosomes) ---------------------------------
snps_GlobalSummStatsTable <- snps_maf01[which(!is_x), ]
snps_GlobalSummStatsTable <- snps_GlobalSummStatsTable %>%
  calc_seg_sites(facets = "Country") %>%
  calc_he(facets = "Country") %>%
  calc_pi(facets = "Country") %>%
  calc_fis(facets = "Country") %>%
  calc_maf(facets = "Country") %>%
  calc_tajimas_d(facet = c("Country"), par = FALSE, global = TRUE) %>%
  calc_allelic_richness(facets = "Country") %>%
  calc_private(facets = "Country", rarefaction = TRUE) %>%
  calc_pairwise_fst(facets = "Country")

# --- pairwise Fst matrix (long -> symmetric) ---------------------------------
long_fst_mat1 <-
  snps_GlobalSummStatsTable@weighted.means %>%
  dplyr::filter(grepl("~", subfacet), facet == "Country") %>%
  dplyr::select(subfacet, mean_fst) %>%
  tidyr::separate(subfacet, "~", into = c("pop1", "pop2"))

long_fst_mat2 <-
  long_fst_mat1 %>%
  dplyr::rename(p2 = pop1, pop1 = pop2) %>%
  dplyr::rename(pop2 = p2) %>%
  dplyr::full_join(long_fst_mat1) %>%
  dplyr::bind_rows(data.frame(pop1 = unique(c(long_fst_mat1$pop2, long_fst_mat1$pop1)),
                              pop2 = unique(c(long_fst_mat1$pop2, long_fst_mat1$pop1)),
                              mean_fst = NA)) %>%
  dplyr::mutate(pop1 = factor(pop1, levels = c("Spain", "France", "Italy", "Australia", "USA")),
                pop2 = factor(pop2, levels = c("Spain", "France", "Italy", "Australia", "USA")[5:1]))

# --- genetic distance matrix -------------------------------------------------
snps_GlobalSummStatsTable <- calc_genetic_distances(snps_GlobalSummStatsTable, facets = "Country")
distances <- get.snpR.stats(snps_GlobalSummStatsTable, facets = "Country", stats = "genetic_distance")

long_dst_mat2 <-
  distances$Country$.base$Edwards %>%
  as.matrix() %>% as.data.frame() %>%
  dplyr::mutate(pop1 = rownames(.)) %>%
  tidyr::pivot_longer(1:5, names_to = "pop2", values_to = "dist") %>%
  dplyr::mutate(dist = ifelse(dist == 0, NA, dist)) %>%
  dplyr::mutate(pop1 = factor(pop1, levels = c("Spain", "France", "Italy", "Australia", "USA")),
                pop2 = factor(pop2, levels = c("Spain", "France", "Italy", "Australia", "USA")[5:1]))

# --- assemble table ----------------------------------------------------------
single_stats <-
  snps_GlobalSummStatsTable@weighted.means %>%
  dplyr::filter(!grepl("~", subfacet), snp.subfacet == ".base", facet == "Country") %>%
  dplyr::select(Population = subfacet, `Seg. Sites` = seg_sites, He = weighted_mean_he,
                Pi = weighted_mean_pi, Richness = weighted_mean_richness,
                Private = total_pa_corrected, Fis = weighted_mean_fis, `Tajima's D` = global_D)

pairwise_stats_fst <-
  long_fst_mat2 %>%
  dplyr::rename(Population = pop1) %>%
  dplyr::mutate(mean_fst = ifelse(is.na(mean_fst), 0, mean_fst)) %>%
  tidyr::pivot_wider(values_from = "mean_fst", names_from = "pop2") %>%
  as.data.frame()

pairwise_stats_dist <-
  long_dst_mat2 %>%
  dplyr::rename(Population = pop1) %>%
  dplyr::mutate(dist = ifelse(is.na(dist), 0, dist)) %>%
  tidyr::pivot_wider(values_from = "dist", names_from = "pop2") %>%
  `colnames<-`(paste0("dst_", colnames(.))) %>%
  dplyr::rename(Population = dst_Population)

sample_size <-
  snps_GlobalSummStatsTable@sample.meta %>%
  dplyr::count(Country) %>%
  dplyr::rename(N = n, Population = Country) %>%
  `rownames<-`(.$Population)

both <-
  sample_size[c("Spain", "France", "Italy", "Australia", "USA"), ] %>%
  dplyr::left_join(single_stats[c(4, 2, 3, 1, 5), ]) %>%
  dplyr::left_join(pairwise_stats_fst[, c(1, 5, 3, 4, 2, 6)]) %>%
  dplyr::left_join(pairwise_stats_dist[, c(1, 5, 3, 4, 2, 6)])

both_print <-
  both %>%
  dplyr::mutate(`Seg. Sites` = round(`Seg. Sites`), He = round(He, 3), Pi = round(Pi, 3),
                Richness = round(Richness, 2), Private = round(Private), Fis = round(Fis, 2),
                `Tajima's D` = round(`Tajima's D`, 3),
                fst_Spain = round(Spain, 3), fst_France = round(France, 3),
                fst_Italy = round(Italy, 3), fst_Australia = round(Australia, 3),
                fst_USA = round(USA, 3),
                dst_Spain = round(dst_Spain, 3), dst_France = round(dst_France, 3),
                dst_Italy = round(dst_Italy, 3), dst_Australia = round(dst_Australia, 3),
                dst_USA = round(dst_USA, 3))

tsv_out <- file.path(dir_summary_stats, "stats_table_maf01.tsv")
write.table(both_print, tsv_out, sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved: ", tsv_out)

# --- gt table (Fst upper triangle, distance lower triangle) ------------------
populations <- both_print$Population
n_pops <- length(populations)
mat_block <- matrix(0, nrow = n_pops, ncol = n_pops)
for (i in 1:n_pops) {
  for (j in 1:n_pops) {
    if (i < j) {
      mat_block[i, j] <- both_print[i, paste0("fst_", populations[j])]
    } else if (i > j) {
      mat_block[i, j] <- both_print[i, paste0("dst_", populations[j])]
    }
  }
}
colnames(mat_block) <- populations

summary_df <- both_print[, 1:9]
final_df <- cbind(summary_df, mat_block)
matrix_values <- na.omit(as.numeric(mat_block))
global_min <- min(matrix_values); global_max <- max(matrix_values)

gt_table <-
  final_df %>%
  gt() %>%
  fmt_integer(columns = c("N", "Seg. Sites", "Private")) %>%
  fmt_number(columns = c("He", "Pi", "Fis", "Tajima's D"), decimals = 3) %>%
  fmt_number(columns = "Richness", decimals = 2) %>%
  fmt_number(columns = 10:14, decimals = 3) %>%
  data_color(columns = 3:9,
             colors = scales::col_numeric(palette = c("white", "gray40"), domain = NULL)) %>%
  data_color(columns = 10:14,
             colors = scales::col_numeric(palette = c("white", "gray40"),
                                          domain = c(global_min, global_max))) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_column_labels()) %>%
  tab_options(table.font.size = 12, table.width = "95%")

gtsave(gt_table, file.path(dir_summary_stats_res, "Global_summstats_table_maf01.docx"))
message("Saved: ", file.path(dir_summary_stats_res, "Global_summstats_table_maf01.docx"))

# =============================================================================
# D6: the X (chr8) with haploid males, and the autosome / X / genome table
# =============================================================================
# Counts-based estimators, applied identically to the autosomal snpR counts (as a
# check that they reproduce snpR) and to the X counts. Input: long data.frame
# key, pop, a (allele count), n (called copies). Rarefied quantities use, per
# site, g = the smallest n among populations (>= 2), as an ADZE-style rarefaction.
# count_stats(): in summary_stats_ci/scripts/bootstrap_ci_helpers.R (shared with summary_stats_demes.R)
source("03_summaryStats/summary_stats_ci/scripts/bootstrap_ci_helpers.R")

# 1. Check: the counts estimators on the AUTOSOMAL snpR counts vs snpR's own values.
a_snp <- get.snpR.stats(snps_GlobalSummStatsTable, facets = "Country", stats = "maf")$single
a_long <- data.frame(key = paste(a_snp$CHROM, a_snp$position), pop = a_snp$subfacet,
                     a = a_snp$min.count, n = a_snp$maj.count + a_snp$min.count)
cs_A <- count_stats(a_long)
message("D6 check -- counts estimators on autosomes vs snpR (Table 1):")
print(dplyr::left_join(cs_A[, c("Population", "Seg. Sites", "Pi", "He", "Richness", "Private", "Tajima's D")],
                       single_stats[, c("Population", "Seg. Sites", "Pi", "He", "Richness", "Private", "Tajima's D")],
                       by = "Population", suffix = c(".counts", ".snpR")))

# 2. X allele counts with haploid males, restricted to the maf1 SNP set.
x_cnt <- x_allele_counts(file.path(dir_pop_maf01, "populations.snps.vcf"))
x_keys <- paste(snps_maf01@snp.meta$CHROM[is_x], snps_maf01@snp.meta$position[is_x])
x_cnt <- x_cnt[paste(x_cnt$CHROM, x_cnt$POS) %in% x_keys, ]
saveRDS(x_cnt, file.path(dir_summary_stats, "x_counts_maf01.rds"))
cs_X <- count_stats(data.frame(key = paste(x_cnt$CHROM, x_cnt$POS), pop = x_cnt$pop,
                               a = x_cnt$alt, n = x_cnt$n))

# 3. Fis on the X: females only (genotype statistic; males are hemizygous).
x_fem <- snps_maf01[which(is_x), which(females(snps_maf01@sample.meta))]
x_fem <- calc_fis(x_fem, facets = "Country")
fis_X <- x_fem@weighted.means %>%
  dplyr::filter(!grepl("~", subfacet), facet == "Country", snp.subfacet == ".base") %>%
  dplyr::select(Population = subfacet, Fis = weighted_mean_fis)
n_fem <- as.data.frame(table(Population = x_fem@sample.meta$Country), responseName = "N_females")

# 4. Assemble autosomes (snpR) / X (counts + female Fis) / genome (SNP-weighted).
tab_A <- single_stats %>%
  dplyr::left_join(cs_A[, c("Population", "n_snps", "theta_W")], by = "Population") %>%
  dplyr::mutate(compartment = "autosomes")
tab_X <- cs_X %>% dplyr::select(-mean_copies) %>%
  dplyr::left_join(fis_X, by = "Population") %>%
  dplyr::left_join(n_fem, by = "Population") %>%
  dplyr::mutate(compartment = "X")
wavg <- function(x, y, wx, wy) (x * wx + y * wy) / (wx + wy)
tab_G <- dplyr::inner_join(tab_A, tab_X, by = "Population", suffix = c(".A", ".X")) %>%
  dplyr::transmute(Population, compartment = "genome",
                   n_snps = n_snps.A + n_snps.X,
                   `Seg. Sites` = `Seg. Sites.A` + `Seg. Sites.X`,
                   He = wavg(He.A, He.X, n_snps.A, n_snps.X),
                   Pi = wavg(Pi.A, Pi.X, n_snps.A, n_snps.X),
                   Richness = wavg(Richness.A, Richness.X, n_snps.A, n_snps.X),
                   Private = Private.A + Private.X,
                   Fis = wavg(Fis.A, Fis.X, n_snps.A, n_snps.X),
                   theta_W = wavg(theta_W.A, theta_W.X, n_snps.A, n_snps.X))
ax_table <- dplyr::bind_rows(tab_A, tab_X, tab_G) %>%
  dplyr::mutate(Population = factor(Population, levels = c("Spain", "France", "Italy", "Australia", "USA")),
                compartment = factor(compartment, levels = c("autosomes", "X", "genome"))) %>%
  dplyr::arrange(Population, compartment) %>%
  dplyr::select(Population, compartment, n_snps, N_females, `Seg. Sites`, He, Pi, theta_W,
                Richness, Private, Fis, `Tajima's D`)
ax_out <- file.path(dir_summary_stats, "stats_table_maf01_AX.tsv")
write.table(ax_table, ax_out, sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved: ", ax_out)
print(as.data.frame(ax_table))

out <- file.path(dir_summary_stats, "summstats.rds")
saveRDS(list(both_print = both_print, long_fst_mat2 = long_fst_mat2,
             long_dst_mat2 = long_dst_mat2, ax_table = ax_table), out)
message("Saved: ", out)
message("summary_stats_global.R completed successfully")
