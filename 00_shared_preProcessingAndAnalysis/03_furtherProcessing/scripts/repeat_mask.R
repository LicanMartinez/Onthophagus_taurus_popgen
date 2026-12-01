# repeat_mask.R  Which SNPs fall inside annotated repeats (multi-metric selection WP)
# Selection scans (pairwise Fst, windowed pi, CLR, local LD) are prone to false
# peaks in repeat-rich regions: collapsed paralogous copies inflate heterozygosity
# and divergence, and pericentromeric / satellite blocks carry atypical recombination.
# This module does not filter a VCF. It measures how many SNPs each repeat class
# would remove and writes the per-SNP flags that the selection scripts use to mask.
#
# No RepeatMasker run is needed: Davidson & Moczek (2024) ship the RepeatMasker
# coordinates (GFF, family names only) and the RepeatModeler2 library, whose FASTA
# headers carry "#Class/Subclass". Simple repeats "(XX)n" and "X-rich" low-complexity
# hits are not in the library and are classified by name.
#
# Mask levels (chosen by OT_REPEAT_MASK in the selection scripts):
#   low_complexity  Simple_repeat + Low_complexity + Satellite
#   all             every annotated repeat (genome is ~53% repeats)
#
# Inputs:  config: path_repeats_gff, path_repeats_lib, dir_pop_maf01, dir_pop_maf05,
#          dir_allele_counts (mac1_R95 site list)
# Outputs: dir_repeat_mask/repeats_classified.bed   (0-based, chr start end family class)
#          dir_repeat_mask/snp_repeat_flags_<set>.tsv (CHROM POS locus class lowcomp any)
#          dir_repeat_mask/repeat_report.tsv         (% SNPs / RAD loci masked per class x set)
#          dir_repeat_mask/repeat_report_by_chrom.tsv
#          dir_repeat_mask/repeat_density_50kb.tsv   (fraction of bp in repeats per 50 kb window)

source("project_tools/config.R")

lowcomp_classes <- c("Simple_repeat", "Low_complexity", "Satellite")

# --- repeat intervals + class -------------------------------------------------

lib_hdr <- grep("^>", readLines(path_repeats_lib), value = TRUE)
lib <- data.frame(
  family = sub("^>([^#]+)#.*", "\\1", lib_hdr),
  class  = sub("^>[^#]+#(\\S+).*", "\\1", lib_hdr)
)
lib$class_main <- sub("/.*", "", lib$class)

gff <- readLines(gzfile(path_repeats_gff))
gff <- gff[!startsWith(gff, "#")]
f <- strsplit(gff, "\t", fixed = TRUE)
rep_df <- data.frame(
  chr    = vapply(f, `[`, "", 1),
  start  = as.integer(vapply(f, `[`, "", 4)),
  end    = as.integer(vapply(f, `[`, "", 5)),
  family = sub('^Target "Motif:([^"]+)".*', "\\1", vapply(f, `[`, "", 9))
)
rm(gff, f)

rep_df$class_main <- lib$class_main[match(rep_df$family, lib$family)]
rep_df$class_main[grepl("^\\(.*\\)n$", rep_df$family)] <- "Simple_repeat"
rep_df$class_main[grepl("-rich$", rep_df$family)]      <- "Low_complexity"
rep_df$class_main[is.na(rep_df$class_main)]            <- "Unclassified"
message("Repeat hits: ", nrow(rep_df), "; classes:")
print(sort(table(rep_df$class_main), decreasing = TRUE))

write.table(data.frame(rep_df$chr, rep_df$start - 1L, rep_df$end, rep_df$family, rep_df$class_main),
            file.path(dir_repeat_mask, "repeats_classified.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

rep_gr <- GenomicRanges::GRanges(rep_df$chr, IRanges::IRanges(rep_df$start, rep_df$end),
                                 class_main = rep_df$class_main)

# --- SNP sets -----------------------------------------------------------------
# CHROM / POS / ID only; the ID "locus:col:strand" gives the RAD locus.

read_vcf_sites <- function(vcf) {
  l <- readLines(vcf)
  l <- l[!startsWith(l, "#")]
  m <- regmatches(l, regexpr("^[^\t]+\t[^\t]+\t[^\t]+", l))
  p <- strsplit(m, "\t", fixed = TRUE)
  data.frame(CHROM = vapply(p, `[`, "", 1),
             POS   = as.integer(vapply(p, `[`, "", 2)),
             locus = sub(":.*", "", vapply(p, `[`, "", 3)))
}

sets <- list(
  maf1 = read_vcf_sites(file.path(dir_pop_maf01, "populations.snps.vcf")),
  maf5 = read_vcf_sites(file.path(dir_pop_maf05, "populations.snps.vcf"))
)
ac <- read.table(file.path(dir_allele_counts, "Italy", "all_sites_ac.tsv"), sep = "\t",
                 col.names = c("CHROM", "POS", "AC", "AN"),
                 colClasses = c("character", "integer", "integer", "integer"))
sets$mac1 <- data.frame(CHROM = ac$CHROM, POS = ac$POS, locus = NA_character_)
rm(ac)

shared <- intersect(unique(sets$maf1$CHROM), unique(rep_df$chr))
if (length(shared) == 0) stop("No scaffold names shared between the repeat GFF and the VCF.")

flag_set <- function(s) {
  gr <- GenomicRanges::GRanges(s$CHROM, IRanges::IRanges(s$POS, width = 1))
  hits <- GenomicRanges::findOverlaps(gr, rep_gr)
  cls <- tapply(rep_gr$class_main[S4Vectors::subjectHits(hits)],
                S4Vectors::queryHits(hits),
                function(x) paste(sort(unique(x)), collapse = ","))
  s$class <- NA_character_
  s$class[as.integer(names(cls))] <- cls
  s$any     <- !is.na(s$class)
  s$lowcomp <- s$any & grepl(paste(lowcomp_classes, collapse = "|"), s$class)
  s
}

report <- list(); by_chrom <- list()
for (nm in names(sets)) {
  s <- flag_set(sets[[nm]])
  write.table(s, file.path(dir_repeat_mask, paste0("snp_repeat_flags_", nm, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # class breakdown: a SNP in several overlapping classes counts in each
  cl <- unlist(strsplit(s$class[s$any], ",", fixed = TRUE))
  tab <- table(cl)
  loci_masked <- function(flag) if (all(is.na(s$locus))) NA_real_ else
    100 * mean(tapply(flag, s$locus, any))
  report[[nm]] <- rbind(
    data.frame(set = nm, level = "class", what = names(tab),
               n_snps = as.integer(tab), pct_snps = 100 * as.integer(tab) / nrow(s),
               pct_loci = NA_real_),
    data.frame(set = nm, level = "mask", what = c("low_complexity", "all"),
               n_snps = c(sum(s$lowcomp), sum(s$any)),
               pct_snps = 100 * c(mean(s$lowcomp), mean(s$any)),
               pct_loci = c(loci_masked(s$lowcomp), loci_masked(s$any))),
    data.frame(set = nm, level = "total", what = "snps", n_snps = nrow(s),
               pct_snps = 100, pct_loci = NA_real_)
  )
  by_chrom[[nm]] <- s %>% group_by(CHROM) %>%
    summarise(n = n(), pct_lowcomp = 100 * mean(lowcomp), pct_any = 100 * mean(any),
              .groups = "drop") %>% mutate(set = nm, .before = 1)
}
report <- do.call(rbind, report)
by_chrom <- do.call(rbind, by_chrom)
write.table(report, file.path(dir_repeat_mask, "repeat_report.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(by_chrom, file.path(dir_repeat_mask, "repeat_report_by_chrom.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(report[report$level != "class", ], row.names = FALSE)

# --- repeat density per 50 kb window (covariate for peaks) --------------------

hdr <- readLines(file.path(dir_pop_maf01, "populations.snps.vcf"), n = 500)
ctg <- grep("^##contig", hdr, value = TRUE)
chr_len <- setNames(as.numeric(sub(".*length=([0-9]+).*", "\\1", ctg)),
                    sub(".*ID=([^,]+),.*", "\\1", ctg))
rep_red <- GenomicRanges::reduce(rep_gr)
lc_red  <- GenomicRanges::reduce(rep_gr[rep_gr$class_main %in% lowcomp_classes])
win <- unlist(GenomicRanges::tileGenome(chr_len[names(chr_len) %in% shared], tilewidth = 5e4))
cov_frac <- function(red) {
  ov <- GenomicRanges::pintersect(
    win[S4Vectors::queryHits(h <- GenomicRanges::findOverlaps(win, red))],
    red[S4Vectors::subjectHits(h)])
  w <- tapply(BiocGenerics::width(ov), S4Vectors::queryHits(h), sum)
  out <- numeric(length(win)); out[as.integer(names(w))] <- w
  out / BiocGenerics::width(win)
}
dens <- data.frame(CHROM = as.character(GenomicRanges::seqnames(win)),
                   start = BiocGenerics::start(win), end = BiocGenerics::end(win),
                   frac_any = cov_frac(rep_red), frac_lowcomp = cov_frac(lc_red))
write.table(dens, file.path(dir_repeat_mask, "repeat_density_50kb.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("Genome fraction in repeats (shared scaffolds): any %.1f%%, low-complexity %.1f%%",
                100 * weighted.mean(dens$frac_any, dens$end - dens$start + 1),
                100 * weighted.mean(dens$frac_lowcomp, dens$end - dens$start + 1)))

message("repeat_mask.R completed successfully")
