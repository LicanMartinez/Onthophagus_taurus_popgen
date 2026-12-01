# gene_windows.R  Gene-model windows for the gene-level scans (D8-genes)
# One window per gene model (Davidson & Moczek 2024 BRAKER2 models, gene_models.R)
# on the scanned chromosomes. The tracks use it through OT_UNIT=gene
# (scans/shared_scripts/window_kernel.R): Gaussian tracks weight a site by
# its distance to the gene BODY (0 inside), cut at 3 sigma; fixed tracks (D, LD)
# take body +/- 2 sigma; CLR = max over the same-sigma grid inside body +/- sigma.
# Models with an identical body are kept once; distinct models sharing a midpoint
# are nudged by 1 bp so (chr, position) stays a unique join key.
#
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds ($models)
# Outputs: 05_selection/scans/shared_files/genes/genes.tsv
#            chr, position (midpoint), start, end, id

source("05_selection/scans/shared_scripts/scan_config.R")
source("05_selection/scans/shared_scripts/window_kernel.R")
m <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$models
m <- m[m$chr %in% scan_chroms, c("chr", "start", "end", "id")]
m <- m[!duplicated(m[, c("chr", "start", "end")]), ]
m$position <- round((m$start + m$end) / 2)
m <- m[order(match(m$chr, scan_chroms), m$position, m$start), ]
while (any(d <- duplicated(m[, c("chr", "position")]))) m$position[d] <- m$position[d] + 1
dir.create(dirname(f_genes), recursive = TRUE, showWarnings = FALSE)
write.table(m[, c("chr", "position", "start", "end", "id")], f_genes, sep = "\t", row.names = FALSE, quote = FALSE)
message(sprintf("%d gene windows on %d chromosomes (median body %.1f kb) -> %s",
                nrow(m), length(unique(m$chr)), median(m$end - m$start) / 1000, f_genes))
