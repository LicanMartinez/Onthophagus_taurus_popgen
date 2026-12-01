# neutral_noncoding.R  Coding-excluded "neutral" SNP set for demographic inference
# Revision item G2.2 (Molecular Ecology): the editor noted that a dataset called
# "neutral" should not contain sites in or beside genes, because linked selection
# distorts exactly the low-frequency tail of the SFS that demographic methods read.
#
# This module does not filter a VCF. It produces the interval/site lists that the
# downstream demographic modules use to do their own filtering:
#   - module 18 (folded SFS -> Stairway Plot 2) uses the non-coding SITE list
#   - module 19 (GONE) uses the genic RANGE list via `plink --exclude range`
#
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds          (models: chr/start/end/id)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts/Italy/all_sites_ac.tsv  (the R>=95% site list)
#          config: params$coding_flank
# Outputs: 00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/genic_ranges.txt  (plink --exclude range)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/17_genic.bed         (0-based, bcftools/awk)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/noncoding_sites.tsv
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/neutral_summary.rds

source("project_tools/config.R")

go_in <- file.path(dir_gene_models, "go.rds")
if (!file.exists(go_in)) stop("Missing input: ", go_in,
  "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/gene_models.R")

# Any population's AC/AN dump carries the same site list (the R>=95% set); Italy
# is used as the reference. These are produced by scripts/16_sweepfinder.sh.
sites_in <- file.path(dir_allele_counts, "Italy", "all_sites_ac.tsv")
if (!file.exists(sites_in)) stop("Missing input: ", sites_in,
  "\nRun first: bash 05_selection/scripts/sweepfinder.sh (in WSL)")

flank <- params$coding_flank

# --- genic intervals ----------------------------------------------------------
# `models` holds one row per transcript (chr/start/end/id) -- i.e. whole gene
# bodies including introns and UTRs, which is the conservative definition of
# "genic" for a neutral set. Overlapping transcripts of the same gene are merged
# so the exclusion list has no double-counted intervals.

models <- readRDS(go_in)$models

genic_gr <-
  GenomicRanges::GRanges(
    seqnames = as.character(models$chr),
    ranges   = IRanges::IRanges(start = pmax(1, models$start - flank),
                                end   = models$end + flank)
  ) %>%
  GenomicRanges::reduce()

message(sprintf("Genic intervals: %d transcripts -> %d merged intervals (+/- %d bp flank), %.1f Mb",
                nrow(models), length(genic_gr), flank,
                sum(BiocGenerics::width(genic_gr)) / 1e6))

# --- SNP sites ----------------------------------------------------------------

sites <- read.table(sites_in, sep = "\t", header = FALSE,
                    col.names = c("CHROM", "POS", "AC", "AN"),
                    colClasses = c("character", "integer", "integer", "integer"))

# Hard guard: the GTF and the VCF must use the same scaffold names. If they ever
# diverge (e.g. a '.'/'_' normalisation applied on one side only), every SNP
# silently classifies as non-coding and the whole "neutral" set is a no-op.
shared_chroms <- intersect(unique(sites$CHROM), as.character(GenomicRanges::seqnames(genic_gr)))
if (length(shared_chroms) == 0) {
  stop("No scaffold names shared between the gene models and the SNP table.\n",
       "  models : ", paste(head(unique(as.character(models$chr)), 3), collapse = ", "), " ...\n",
       "  SNPs   : ", paste(head(unique(sites$CHROM), 3), collapse = ", "), " ...")
}

snps_gr <- GenomicRanges::GRanges(
  seqnames = sites$CHROM,
  ranges   = IRanges::IRanges(start = sites$POS, width = 1)
)

sites$genic <- IRanges::overlapsAny(snps_gr, genic_gr)

n_tot <- nrow(sites)
n_nc  <- sum(!sites$genic)
message(sprintf("SNP sites: %d total -> %d non-coding (%.1f%%), %d genic (%.1f%%)",
                n_tot, n_nc, 100 * n_nc / n_tot, n_tot - n_nc, 100 * (n_tot - n_nc) / n_tot))

if (n_nc < 1000) {
  stop("Only ", n_nc, " non-coding SNPs survive a ", flank, " bp flank -- too few for ",
       "demographic inference. Lower params$coding_flank in scripts/00_config.R.")
}

# --- outputs ------------------------------------------------------------------

# plink --exclude range: 1-based inclusive, whitespace-delimited, 4th col = label
plink_ranges <- data.frame(
  CHR   = as.character(GenomicRanges::seqnames(genic_gr)),
  START = BiocGenerics::start(genic_gr),
  END   = BiocGenerics::end(genic_gr),
  NAME  = paste0("genic", seq_along(genic_gr))
)
out_plink <- file.path(dir_neutral_noncoding, "genic_ranges.txt")
write.table(plink_ranges, out_plink, sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)
message("Saved: ", out_plink, " (", nrow(plink_ranges), " intervals)")

# BED: 0-based half-open, for bcftools -T / awk
out_bed <- file.path(dir_neutral_noncoding, "genic.bed")
write.table(data.frame(plink_ranges$CHR, plink_ranges$START - 1L, plink_ranges$END),
            out_bed, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
message("Saved: ", out_bed)

out_sites <- file.path(dir_neutral_noncoding, "noncoding_sites.tsv")
write.table(sites[!sites$genic, c("CHROM", "POS")], out_sites, sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)
message("Saved: ", out_sites, " (", n_nc, " sites)")

# L (total callable sites) comes from the Stacks populations log, which reports
# it exactly -- "all/variant/polymorphic sites: 17986279/173492/..." for the
# mac1_R95 set. The non-coding share of L is taken to be the non-coding share of
# the variant sites: RAD loci are distributed near-randomly with respect to gene
# models, so the two proportions match closely. Recorded here (rather than
# hardcoded downstream) so module 18 has a single provenance for its theta scaling.
pop_log <- file.path(dir_admix_Q, "populations.log")   # = populations_mac1_R95_all192 (path fixed 2026-10-13: the pre-reorg one returned L = NA)
L_all <- NA_real_
if (file.exists(pop_log)) {
  ln <- grep("all/variant/polymorphic sites:", readLines(pop_log, warn = FALSE), value = TRUE)
  if (length(ln)) {
    L_all <- as.numeric(sub(".*sites:\\s*([0-9]+)/.*", "\\1", ln[1]))
  }
}
if (is.na(L_all)) warning("Could not read L from ", pop_log, "; module 18 will need it set manually.")

summary_obj <- list(
  flank            = flank,
  n_transcripts    = nrow(models),
  n_genic_intervals= length(genic_gr),
  genic_bp         = sum(BiocGenerics::width(genic_gr)),
  n_sites_total    = n_tot,
  n_sites_noncoding= n_nc,
  noncoding_frac   = n_nc / n_tot,
  L_all_callable   = L_all,
  L_noncoding      = L_all * (n_nc / n_tot)
)
out_rds <- file.path(dir_neutral_noncoding, "neutral_summary.rds")
saveRDS(summary_obj, out_rds)
message("Saved: ", out_rds)
message(sprintf("L (all callable) = %s ; L (non-coding, for theta) = %s",
                format(L_all, big.mark = ","),
                format(round(summary_obj$L_noncoding), big.mark = ",")))

message("neutral_noncoding.R completed successfully")
