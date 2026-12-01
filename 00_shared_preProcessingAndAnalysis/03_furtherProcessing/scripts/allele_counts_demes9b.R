# allele_counts_demes9b.R  Per-deme allele counts for the D14 deme-set check (BayPass demes9b / demes7b / demes7u),
# on Windows R (no WSL: written 2026-10-20 while WSL would not start). Same tables as allele_counts.sh
# (all_sites_ac.tsv: CHROM POS AC AN, every sample diploid) plus x_hap_ac.tsv (chr8, haploid males):
#   Italy_A, Italy_B          new: the two RADpainter coancestry clusters of Italy (popmap_demes9b.txt); autosomes
#                             streamed from the mac1 R95 VCF, X from x_allele_counts() as x_haploid_counts.R
#   Australia_WestCanberra    sum of Australia_West + Australia_Canberra (allele_counts_demes9/)
#   USA                       sum of USA_Florida + USA_east + USA_midWest (for demes7u)
#   Spain, France, Australia_East, USA_Florida, USA_east, USA_midWest   copied from allele_counts_demes9/
#   Australia_West, Australia_Canberra   copied too, for demes10 (demes9 with Italy split)
# Sums are exact: the demes are disjoint sample sets and AC / AN are counts.
# Outputs: 00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts_demes9b/<deme>/{all_sites_ac,x_hap_ac}.tsv
# Run from the repo root: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/allele_counts_demes9b.R

source("project_tools/config.R")
FP <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing"
src <- file.path(FP, "allele_counts_demes9"); out <- file.path(FP, "allele_counts_demes9b")
vcf <- "00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.snps.vcf"
popmap <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9b.txt"
files <- c("all_sites_ac.tsv", "x_hap_ac.tsv")
rd <- function(d, f) read.delim(file.path(d, f), header = FALSE, col.names = c("CHROM", "POS", "AC", "AN"),
                                colClasses = c("character", rep("integer", 3)))
wr <- function(x, pop, f) { dir.create(file.path(out, pop), recursive = TRUE, showWarnings = FALSE)
  write.table(x, file.path(out, pop, f), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE) }
add <- function(pops, f) { x <- lapply(pops, function(p) rd(file.path(src, p), f)); k <- paste(x[[1]]$CHROM, x[[1]]$POS)
  for (y in x[-1]) { stopifnot(identical(k, paste(y$CHROM, y$POS))); x[[1]]$AC <- x[[1]]$AC + y$AC; x[[1]]$AN <- x[[1]]$AN + y$AN }
  x[[1]] }

for (p in c("Spain", "France", "Australia_East", "Australia_West", "Australia_Canberra", "USA_Florida", "USA_east", "USA_midWest"))
  for (f in files) { dir.create(file.path(out, p), recursive = TRUE, showWarnings = FALSE); file.copy(file.path(src, p, f), file.path(out, p, f), overwrite = TRUE) }
for (f in files) { wr(add(c("Australia_West", "Australia_Canberra"), f), "Australia_WestCanberra", f)
                   wr(add(c("USA_Florida", "USA_east", "USA_midWest"), f), "USA", f) }

# Italy_A / Italy_B: stream the VCF (1.2 GB) keeping only the Italian columns
pm <- read.table(popmap, col.names = c("sample", "pop")); ita <- c("Italy_A", "Italy_B")
con <- file(vcf, "r"); hdr <- NULL
repeat { l <- readLines(con, n = 1); if (startsWith(l, "#CHROM")) { hdr <- strsplit(l, "\t", fixed = TRUE)[[1]]; break } }
col <- lapply(setNames(ita, ita), function(p) match(pm$sample[pm$pop == p], hdr))
stopifnot(!anyNA(unlist(col)))
acc <- lapply(setNames(ita, ita), function(p) list())
repeat {
  l <- readLines(con, n = 20000); if (!length(l)) break
  f <- strsplit(l, "\t", fixed = TRUE)
  chr <- vapply(f, `[`, "", 1); pos <- as.integer(vapply(f, `[`, "", 2))
  for (p in ita) {
    g <- do.call(rbind, lapply(f, function(x) substr(x[col[[p]]], 1, 3)))
    a1 <- substr(g, 1, 1); a2 <- substr(g, 3, 3); ok1 <- (a1 == "0" | a1 == "1"); ok2 <- (a2 == "0" | a2 == "1")
    acc[[p]][[length(acc[[p]]) + 1]] <- data.frame(CHROM = chr, POS = pos,
      AC = rowSums((a1 == "1") + (a2 == "1")), AN = rowSums(ok1 + ok2))
  }
}
close(con)
x <- x_allele_counts(file.path(FP, "allele_counts/chr8_mac1.vcf"), popmap = popmap)
for (p in ita) {
  wr(do.call(rbind, acc[[p]]), p, "all_sites_ac.tsv")
  y <- x[x$pop == p, ]; wr(data.frame(CHROM = y$CHROM, POS = y$POS, AC = y$alt, AN = y$n), p, "x_hap_ac.tsv")
  message(sprintf("%s: %d samples, %d sites", p, length(col[[p]]), sum(sapply(acc[[p]], nrow))))
}
message("allele_counts_demes9b.R completed successfully")
