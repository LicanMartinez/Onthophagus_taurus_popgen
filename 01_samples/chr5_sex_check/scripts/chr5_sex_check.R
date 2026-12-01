# chr5_sex_check.R  Is chr5 a sex chromosome? (multi-metric selection WP)
# Windowed Fst puts the whole of chr5 (~2-12 Mb) far above the genome in every
# pair involving Spain. A chromosome-wide block is the signature of a sex
# chromosome sampled with unequal sex ratios (hemizygous males read as
# homozygotes) or of a large inversion -- not of a sweep. If chr5 is the X,
# males show near-zero heterozygosity on chr5 but normal autosomal heterozygosity,
# i.e. the per-individual het ratio chr5/autosomes is bimodal (~0 vs ~1).
#
# Inputs:  dir_pop_maf01/populations.snps.vcf ; path_ods (sample metadata, sex if recorded)
# Outputs: 01_samples/chr5_sex_check/files/ind_het_chr5.tsv
#          01_samples/chr5_sex_check/results/het_ratio_chr5.{png,pdf}

source("project_tools/config.R")
out_dir <- dir_chr5_sex; res_dir <- dir_chr5_sex_res   # files/ (read back via path_sex) | results/ (figures)

l <- readLines(file.path(dir_pop_maf01, "populations.snps.vcf"))
hdr <- strsplit(grep("^#CHROM", l, value = TRUE), "\t", fixed = TRUE)[[1]]
l <- l[!startsWith(l, "#")]
f <- strsplit(l, "\t", fixed = TRUE); rm(l)
chrom <- vapply(f, `[`, "", 1)
gt <- do.call(rbind, lapply(f, function(x) substr(x[10:length(x)], 1, 3))); rm(f)
colnames(gt) <- hdr[10:length(hdr)]

is_het  <- gt == "0/1" | gt == "1/0"
called  <- gt != "./."
grp <- ifelse(chrom == "chr5", "chr5", ifelse(chrom %in% pbs_drop_chroms, NA, "auto"))
het_rate <- function(g) colSums(is_het[grp %in% g, , drop = FALSE]) / colSums(called[grp %in% g, , drop = FALSE])

ind <- data.frame(sample = colnames(gt), het_chr5 = het_rate("chr5"), het_auto = het_rate("auto"))
ind$ratio <- ind$het_chr5 / ind$het_auto

# also each other chromosome, to see whether chr5 is unique
chr_ratio <- sapply(setdiff(unique(chrom[!is.na(grp)]), character()), function(ch)
  median(colSums(is_het[chrom == ch, ]) / colSums(called[chrom == ch, ]) / ind$het_auto))
message("Median per-individual het ratio (chr / autosomes), by chromosome:")
print(round(sort(chr_ratio), 3))

pm <- read.table("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries.txt",
                 col.names = c("sample", "Country"))
ind <- merge(ind, pm, by = "sample", all.x = TRUE)

# Recorded sex/morph (lab metadata). Male morphs (minor/int/major) share one
# genetics, so they collapse to M; "large F" is F.
meta <- readxl::read_excel("00_shared_preProcessingAndAnalysis/01_data/metadata/Specimens extracted.xlsx",
                           sheet = "Samples for CDGenomics")
morph <- as.character(meta$`Sex/morph`)[match(sub("_sorted_algn$", "", ind$sample), as.character(meta$ID))]
ind$morph <- morph
ind$sex <- ifelse(grepl("M$", morph), "M", ifelse(grepl("F$", morph), "F", NA))
# per-chromosome het for the X candidate from Davidson & Moczek 2024 (chr8)
het_ch <- function(ch) colSums(is_het[chrom == ch, ]) / colSums(called[chrom == ch, ])
ind$het_chr8 <- het_ch("chr8")[ind$sample]
# Inferred sex: in the native samples chr5 heterozygosity is bimodal; the high
# mode (~2x autosomes, from Y reads collapsing onto the X) = males. Invasive
# samples are all in the low mode (females).
ind$sex_inferred <- ifelse(ind$ratio > 1.3, "M", "F")

# Which chromosome separates the sexes? Per chromosome, the male/female ratio
# of median heterozygosity (an X shows a large departure from 1; an autosome ~1).
sex_by_chr <- sapply(unique(chrom[!is.na(grp)]), function(ch) {
  h <- colSums(is_het[chrom == ch, ]) / colSums(called[chrom == ch, ])
  s <- ind$sex_inferred[match(names(h), ind$sample)]
  c(M = median(h[s == "M"]), F = median(h[s == "F"]))
})
message("Median heterozygosity by inferred sex, per chromosome:")
print(round(t(sex_by_chr), 3))

write.table(ind, file.path(out_dir, "ind_het_chr5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("Per-country het ratio chr5/autosomes; n with ratio < 0.3:")
print(ind %>% group_by(Country) %>%
        summarise(n = n(), median_ratio = median(ratio), n_low = sum(ratio < 0.3),
                  median_het_auto = median(het_auto), .groups = "drop"))
message("Recorded sex x inferred (chr5 het ratio > 1.3):")
print(table(recorded = ind$sex, inferred = ind$sex_inferred, useNA = "ifany"))
message("Median het by recorded sex (auto / chr5 / chr8):")
print(ind %>% group_by(sex) %>% summarise(n = n(), auto = median(het_auto),
        chr5 = median(het_chr5), chr8 = median(het_chr8), .groups = "drop"))

pl <- ind %>% tidyr::pivot_longer(c(het_chr5, het_chr8), names_to = "chrom", values_to = "het") %>%
  dplyr::mutate(chrom = sub("het_", "", chrom))
g <- ggplot(pl, aes(het_auto, het, colour = Country, shape = sex)) +
  geom_abline(slope = 1, linetype = 2, colour = "grey50") +
  geom_point(size = 1.6, alpha = 0.8) +
  scale_shape_manual(values = c(F = 16, M = 2), na.value = 4) +
  facet_grid(chrom ~ Country) +
  labs(x = "Observed heterozygosity, autosomes", y = "Observed heterozygosity, chromosome",
       shape = "Recorded sex") +
  theme_bw(base_size = 9)
for (ext in c("png", "pdf")) ggsave(file.path(res_dir, paste0("het_ratio_chr5.", ext)), g,
                                    width = 22, height = 12, units = "cm", dpi = 300)
message("chr5_sex_check.R completed successfully")
