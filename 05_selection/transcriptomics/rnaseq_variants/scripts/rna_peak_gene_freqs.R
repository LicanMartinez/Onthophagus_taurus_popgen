# rna_peak_gene_freqs.R  Do the RNA-seq SNPs of the genes under each curated C2 peak repeat the frequency pattern of
# the peak's RAD SNPs? Replica of scans/baypass/pop_contrasts/c2only_freq_panel_demes.png with one line per gene.
#   - Genes: those under the curated interval (c2only_zooms_gene_key.tsv) with RNA SNPs (rnaseq_variants.R).
#   - SNPs of a gene: those differentiated in the lineage's source contrast (|dp| >= OT_RNA_DP, default 0.2;
#     Australia peaks WA vs IT, North America peaks NC vs WA), polarized to the allele raised in the invader.
#     The filter and the polarization force the rise in the source contrast; the test is where the third population
#     falls (for North America: is IT intermediate, WA low, NC high, as in the RAD?).
#   - Per gene: mean frequency per population, bars = +-1 SD across its SNPs, label = gene key or id (n SNPs).
#   - Black dashed line: mean of the peak's RAD SNPs above POD 99.9 % in the matching demes (Italy, Australia_West,
#     USA_east; c2_peak_snp_freqs.tsv).
# Inputs:  files/rna_snps_freq.tsv.gz ; scans/baypass/pop_contrasts/{c2only_zooms_gene_key.tsv, files/c2only/c2_peak_curation.tsv,
#          files/c2only/c2_peak_snp_freqs.tsv}
# Outputs: results/peak_gene_freqs.png ; files/peak_gene_freqs.tsv
# Run from the repo root: Rscript 05_selection/transcriptomics/rnaseq_variants/scripts/rna_peak_gene_freqs.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
R <- "05_selection/transcriptomics/rnaseq_variants"; B <- "05_selection/scans/baypass/pop_contrasts"
dpmin <- as.numeric(Sys.getenv("OT_RNA_DP", "0.2"))
cur <- fread(file.path(B, "files/c2only/c2_peak_curation.tsv"), encoding = "UTF-8")
key <- fread(file.path(B, "c2only_zooms_gene_key.tsv"), encoding = "UTF-8")[, gene_id := sub("\\.t\\d+$", "", gene_id)]
fq <- fread(file.path(R, "files/rna_snps_freq.tsv.gz"))
rad <- fread(file.path(B, "files/c2only/c2_peak_snp_freqs.tsv"))
src <- list(Australia = list(inv = "p_WA", src = "p_IT", col = "#7A5CB0"), `North America` = list(inv = "p_NC", src = "p_WA", col = "#3F8F3A"))

# SNPs of the genes under each peak, differentiated in the source contrast, polarized
d <- rbindlist(lapply(seq_len(nrow(cur)), function(i) { pk <- cur[i]; L <- src[[pk$lineage]]
  g <- key[peak == pk$peak]
  x <- fq[gene %in% g$gene_id]; if (!nrow(x)) return(NULL)
  dlt <- x[[L$inv]] - x[[L$src]]; x <- x[abs(dlt) >= dpmin]; if (!nrow(x)) return(NULL)
  flip <- (x[[L$inv]] - x[[L$src]]) < 0
  for (p in c("p_IT", "p_WA", "p_NC")) set(x, j = p, value = ifelse(flip, 1 - x[[p]], x[[p]]))
  x[, .(peak = pk$peak, lineage = pk$lineage, gene, CHROM, POS, effect, p_IT, p_WA, p_NC)] }))
d[, lab := { k <- key$key[match(gene, key$gene_id)]; ifelse(is.na(k) | k == "", gene, sub(".*_", "", k)) }]
gs <- melt(d, id.vars = c("peak", "lineage", "gene", "lab", "CHROM", "POS", "effect"), measure.vars = c("p_IT", "p_WA", "p_NC"),
           variable.name = "pop", value.name = "freq")[, .(mean = mean(freq), sd = sd(freq), n = .N), by = .(peak, lineage, gene, lab, pop)]
gs[is.na(sd), sd := 0]
fwrite(gs, file.path(R, "files/peak_gene_freqs.tsv"), sep = "\t")

# RAD reference: matching demes, mean of the peak's POD 99.9 % SNPs
rr <- rad[pop %in% c("Italy", "Australia_West", "USA_east"), .(mean = mean(freq)), by = .(peak, pop)]
rr[, pop := c(Italy = "p_IT", Australia_West = "p_WA", USA_east = "p_NC")[pop]]

ids <- c(sort(cur[lineage == "Australia"]$peak), sort(cur[lineage == "North America"]$peak))
nsnp <- d[, .N, by = peak]; ngen <- gs[, uniqueN(gene), by = peak]
ttl <- setNames(sprintf("%s%s (%s genes, %s SNPs)", cur$peak, ifelse(is.na(cur$cherry_labels) | cur$cherry_labels == "", "", paste0("  ", cur$cherry_labels)), ifelse(is.na(ngen$V1[match(cur$peak, ngen$peak)]), 0, ngen$V1[match(cur$peak, ngen$peak)]),
                        ifelse(is.na(nsnp$N[match(cur$peak, nsnp$peak)]), 0, nsnp$N[match(cur$peak, nsnp$peak)])), cur$peak)
pops <- c("p_IT", "p_WA", "p_NC"); plab <- c("Italy (IT)", "Australia W (WA)", "USA NC (NC)")
for (t in list(gs, rr)) { t[, peak := factor(peak, levels = ids)]; t[, x := match(pop, pops)] }
gs[, lineage := factor(lineage, levels = names(src))]
bg <- data.table(xmin = c(1.5, 2.5), xmax = c(2.5, 3.5), fill = c("#C9B3EE", "#B3DFA8"))
pop_fill <- c(p_IT = "#FFFF00", p_WA = "#68228A", p_NC = "#32CD32")   # config.R: Italy, Australia West, USA east
dg <- 0.08   # dodge so the genes' bars do not overlap
gs[, xo := x + (as.integer(factor(gene)) %% 5 - 2) * dg / 2, by = peak]
end <- gs[pop == "p_NC"][, lab2 := sprintf("%s (%d)", lab, n)]
g <- ggplot(gs, aes(xo, mean, group = gene)) +
  geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill), alpha = 0.5, inherit.aes = FALSE) +
  scale_fill_identity() +
  geom_vline(xintercept = c(1.5, 2.5), linetype = "dashed", linewidth = 0.35, colour = "grey30") +
  geom_line(data = rr, aes(x, mean, group = 1), colour = "black", linetype = "22", linewidth = 0.7, inherit.aes = FALSE) +
  geom_point(data = rr, aes(x, mean), shape = 23, fill = "black", size = 2, inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = pmax(0, mean - sd), ymax = pmin(1, mean + sd), colour = lineage), width = 0.06, linewidth = 0.35, alpha = 0.7) +
  geom_line(aes(colour = lineage), linewidth = 0.45, alpha = 0.75) +
  scale_colour_manual(values = sapply(src, `[[`, "col"), guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_point(aes(fill = pop), shape = 21, colour = "black", stroke = 0.35, size = 2.2) +
  scale_fill_manual(values = pop_fill, guide = "none") +
  geom_text_repel(data = end, aes(xo, mean, label = lab2), size = 2.3, nudge_x = 0.35, direction = "y", hjust = 0,
                  segment.size = 0.2, segment.colour = "grey60", min.segment.length = 0, max.overlaps = 30) +
  scale_x_continuous(breaks = 1:3, labels = plab, limits = c(0.7, 4.1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  ggh4x::facet_wrap2(~ peak, ncol = 3, drop = FALSE, labeller = as_labeller(ttl),
                     strip = ggh4x::strip_themed(text_x = ggh4x::elem_list_text(
                       colour = ifelse(cur$lineage[match(ids, cur$peak)] == "Australia", "#5B2A93", "#2E6B2A")))) +
  labs(x = NULL, y = "RNA-seq frequency of the allele raised in the invader") +
  theme_bw(10) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                       strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8.5),
                       axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(R, "results/peak_gene_freqs.png"), g, width = 8.5, height = 2.4 * 3 + 0.6, dpi = 300, bg = "white")
print(gs[pop == "p_NC", .(peak, gene, lab, n)][order(peak)])
message("rna_peak_gene_freqs.R completed successfully")
