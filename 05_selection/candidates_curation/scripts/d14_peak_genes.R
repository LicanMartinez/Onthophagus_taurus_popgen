# d14_peak_genes.R  Literature reading of the genes under the 9 canonical D14 peaks (BayPass C2 vs the ABC source).
# Every gene of the curated intervals (c2only_zooms_gene_key.tsv: 6 Australian peaks, 3 North American) is matched
# against the literature families (files/literature_gene_list.tsv) on its OT2 and ecdysozoan best-hit annotation;
# TE-like models (same regex as c2_peaks.R) never count. The hand pick shown in the figures (cherry_genes of
# c2_peak_curation.tsv) is carried as `figure_pick`. A filter for interpretation, not a test: it adds no evidence of
# selection, and a gene without a family is not evidence against anything.
# Inputs:  scans/baypass/pop_contrasts/{c2only_zooms_gene_key.tsv, files/c2only/c2_peak_curation.tsv} ;
#          files/literature_gene_list.tsv (literature_gene_list.R) ; 00_shared.../gene_models/go.rds (best hits)
# Outputs: files/d14_peak_genes.tsv    one row per gene x peak: annotation, te_like, literature family/trait/source
#          files/d14_peak_summary.tsv  one row per peak: genes, informative, TE-like, with a family, which ones
# Run from the repo root: Rscript 05_selection/candidates_curation/scripts/d14_peak_genes.R

suppressPackageStartupMessages(library(data.table))
B <- "05_selection/scans/baypass/pop_contrasts"; D <- "05_selection/candidates_curation/files"
key <- fread(file.path(B, "c2only_zooms_gene_key.tsv"), encoding = "UTF-8")
cur <- fread(file.path(B, "files/c2only/c2_peak_curation.tsv"), encoding = "UTF-8")
lit <- fread(file.path(D, "literature_gene_list.tsv"))
bh  <- as.data.table(readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits)
te  <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"

g <- key[, .(peak, lineage, chr, start, end, key, gene = gene_id, name, figure_pick = literature_pick)]
g[, `:=`(OT2_description = bh$OT2_description[match(gene, bh$id)], ecdy_description = bh$ecdy_description[match(gene, bh$id)])]
g[, te_like := grepl(te, OT2_description) | grepl(te, ecdy_description) | grepl(te, name)]
g[, informative := name != "no informative annotation"]
hits <- lapply(paste(g$OT2_description, g$ecdy_description, g$name), function(x)
  which(vapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE), logical(1))))
g[, lit_family := vapply(hits, function(h) paste(lit$family[h], collapse = "; "), "")]
g[, lit_trait  := vapply(hits, function(h) paste(lit$trait[h], collapse = "; "), "")]
g[, lit_source := vapply(hits, function(h) paste(unique(unlist(strsplit(lit$source[h], ";"))), collapse = ";"), "")]
g[te_like == TRUE, c("lit_family", "lit_trait", "lit_source") := ""]
g[, gene := sub("\\.t\\d+$", "", gene)]; g <- unique(g, by = c("peak", "gene"))   # one row per gene, not per transcript
ids <- c(sort(cur[lineage == "Australia"]$peak), sort(cur[lineage == "North America"]$peak))
g[, peak := factor(peak, levels = ids)]; setorder(g, peak, start)
fwrite(g, file.path(D, "d14_peak_genes.tsv"), sep = "\t")

lab <- function(x) ifelse(nzchar(x$key), sub(".*_", "", x$key), x$gene)
s <- g[, .(lineage = lineage[1], chr = chr[1], n_genes = .N, n_informative = sum(informative), n_te_like = sum(te_like),
           n_literature = sum(nzchar(lit_family)),
           literature_genes = paste(sprintf("%s %s (%s)", gene[nzchar(lit_family)], name[nzchar(lit_family)], lit_family[nzchar(lit_family)]), collapse = " | ")),
       by = peak]
s[, figure_label := cur$cherry_labels[match(peak, cur$peak)]]
fwrite(s, file.path(D, "d14_peak_summary.tsv"), sep = "\t")
print(s[, .(peak, lineage, n_genes, n_informative, n_te_like, n_literature, figure_label)])
message(sprintf("%d genes in %d peaks; %d with a literature family", nrow(g), nrow(s), sum(nzchar(g$lit_family))))
message("d14_peak_genes.R completed successfully")
