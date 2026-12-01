# x_haploid_counts.R  Per-population allele counts on the X (chr8) with haploid males
# D6 (admin_docs/PLAN.md): all_sites_ac.tsv (allele_counts.sh, bcftools AC/AN)
# counts every sample as diploid; on the X males are hemizygous. This rebuilds the
# chr8 rows with 1 copy per male, 2 per female, male het calls -> missing, in the
# same CHROM POS AC AN format, so consumers (sweepfinder.sh SF_X=hap) can swap
# them in for the diploid chr8 rows.
#
# Inputs:  allele_counts/chr8_mac1.vcf (written by allele_counts.sh) ; path_sex
# Outputs: allele_counts/<pop>/x_hap_ac.tsv  (no header, tab-separated)

#          OT_AC_SET=demes9 -> popmap_demes9.txt, allele_counts_demes9/<deme>/ (BayPass, D10)

source("project_tools/config.R")
vcf <- file.path(dir_allele_counts, "chr8_mac1.vcf")
if (!file.exists(vcf)) stop("Missing ", vcf, "\nRun first: allele_counts.sh (WSL)")

ac_set <- Sys.getenv("OT_AC_SET", "countries")
popmap <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries.txt"
if (ac_set %in% c("demes9", "demes9b")) {   # demes9b: Italy in 2 coancestry clusters, Australia East vs West+Canberra
  popmap <- paste0("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_", ac_set, ".txt")
  dir_allele_counts <- paste0(dir_allele_counts, "_", ac_set)
} else if (ac_set == "demes9_r80mac3") {   # relaxed SNP set (BayPass filter sensitivity): own chr8 VCF from CCAD
  popmap <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9.txt"
  dir_allele_counts <- paste0(dir_allele_counts, "_demes9_r80mac3")
  vcf <- file.path(dir_allele_counts, "chr8_r80mac3.vcf")
} else if (ac_set == "sitesNA") {   # GEA within North America (D10): one table per site
  popmap <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_sites.txt"
  dir_allele_counts <- paste0(dir_allele_counts, "_sitesNA")
}
ac <- x_allele_counts(vcf, popmap = popmap)
if (ac_set == "sitesNA") ac <- ac[ac$pop %in% list.files(dir_allele_counts), ]   # the sites allele_counts.sh kept
for (p in unique(ac$pop)) {
  d <- ac[ac$pop == p, ]
  d <- d[order(d$POS), ]
  dir.create(file.path(dir_allele_counts, p), showWarnings = FALSE)
  write.table(d[, c("CHROM", "POS", "alt", "n")], file.path(dir_allele_counts, p, "x_hap_ac.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  message(sprintf("%s: %d chr8 sites, max copies %d", p, nrow(d), max(d$n)))
}
message("x_haploid_counts.R completed successfully")
