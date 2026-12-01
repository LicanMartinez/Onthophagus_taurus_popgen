# rna_candidates_structures.R  Gene structure of the RAD ZCA literature-family candidates (files/branch_peaks_table_main.tsv,
# column literature_genes) with every RAD and RNA-seq SNP inside the gene model, on demes10 (D15).
#   SNPs: RNA = triangles (RNA ZCA p of the focal population, WA for A* peaks, NC for N* peaks); RAD = circles (demes10
#   ZCA p of the focal country). Colour = effect on the transcript: red missense / stop / start, blue synonymous, grey
#   non-coding (UTR, intron, splice region, flanking); RAD SNPs in a CDS that the RNA calls did not annotate are
#   "coding, effect unknown" (gold). Dashed line at p = 0.01. Arcs below the model = STAR splice junctions of the
#   RNA-seq (>= 3 unique reads; width ~ log10 reads).
#   doublesex is one gene split in two models (jg10020 + jg10022, joined by a STAR junction): drawn merged. A gene in
#   two windows (A6 / A6b, N4 / N4b) is drawn once.
#   Genes with at least one SNP at p < 0.01 (RAD or RNA): stacked in one multipanel figure with a common legend; to the
#   right of each gene, the allele frequency of its significant SNPs only (RAD: ALT in the 10 demes; RNA: ALT in IT, NC,
#   WA). Genes without: one figure each in results/no_significant_snps/.
# Inputs:  ../files/{branch_peaks_table_main.tsv, rna_zca_snps.tsv.gz, baypass_snps_zca.tsv.gz} ; ../RNA/files/star_sj_pooled.tsv.gz ;
#          genes.tsv ; go.rds ; Otau3.gtf ; rnaseq_variants/files/{rnaseq_snps.tsv.gz (ANN), rna_snps_freq.tsv.gz} ;
#          allele_counts_demes9b/<deme>/{all_sites_ac,x_hap_ac}.tsv ; populations_mac1_R95_all192 VCF (REF/ALT)
# Outputs: results/candidates_significant.{png,pdf} ; results/no_significant_snps/<peak>_<gene>_<name>.png ;
#          files/{candidate_snps.tsv, candidate_protein_variants.tsv (RNA missense / stop at p < 0.01, for jhamt_allele_balance.R)}
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/RNA_candidatesOnly/scripts/rna_candidates_structures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
B <- "05_selection/scans/baypass/pop_branches_demes10"; O <- file.path(B, "RNA_candidatesOnly"); R <- file.path(O, "results")
NS <- file.path(R, "no_significant_snps"); dir.create(NS, showWarnings = FALSE, recursive = TRUE); dir.create(file.path(O, "files"), showWarnings = FALSE)
unlink(c(list.files(R, pattern = "\\.(png|pdf)$", full.names = TRUE), list.files(NS, full.names = TRUE)))
thr <- 0.01; min_sj <- 3
AC <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts_demes9b"
demes <- c("Spain", "France", "Italy_A", "Italy_B", "Australia_West", "Australia_East", "Australia_Canberra", "USA_Florida", "USA_east", "USA_midWest")
dlab <- c("Spain", "France", "Italy A", "Italy B", "Aus W", "Aus E", "Canberra", "USA FL", "USA east", "USA MW")
merge_models <- list(jg10020 = c("jg10020", "jg10022"))   # first model id = the merged gene's id

# --- candidates: one row per gene (merged models, peaks pasted) -------------------------------------------------------
pk <- fread(file.path(B, "files/branch_peaks_table_main.tsv"), encoding = "UTF-8")[literature_genes != ""]
cand <- pk[, { x <- strsplit(literature_genes, "; ", fixed = TRUE)[[1]]
  .(gene = sub(".*\\((jg[0-9]+)\\)$", "\\1", x), lit_name = sub(" \\(jg[0-9]+\\)$", "", x)) }, by = id]
for (m in names(merge_models)) cand[gene %in% merge_models[[m]], gene := m]
cand <- cand[, .(peak = paste(unique(id), collapse = ", "), lit_name = lit_name[1]), by = gene]
cand[, focal := fifelse(startsWith(peak, "A"), "WA", "NC")]
genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))[, id := sub("\\.t1$", "", id)]
cand[, models := lapply(gene, function(g) if (g %in% names(merge_models)) merge_models[[g]] else g)]
cand[, `:=`(chr = sapply(models, function(m) genes$chr[match(m[1], genes$id)]),
            gstart = sapply(models, function(m) min(genes$start[genes$id %in% m])), gend = sapply(models, function(m) max(genes$end[genes$id %in% m])))]
cand[gene %in% names(merge_models), lit_name := paste0(lit_name, " (", sapply(models, paste, collapse = " + "), ", merged)")]
message(nrow(cand), " candidate genes")

# --- gene models and junctions ---------------------------------------------------------------------------------------
gl <- readLines("00_shared_preProcessingAndAnalysis/01_data/genome_annotation/Otau3.gtf")
gl <- gl[!startsWith(gl, "#") & grepl("\t(exon|CDS)\t", gl) & grepl(paste(unlist(cand$models), collapse = "|"), gl)]
gtf <- fread(text = gl, sep = "\t", header = FALSE, quote = "", col.names = c("chr", "src", "type", "start", "end", "score", "strand", "frame", "attr"))
gtf[, tx := sub('.*transcript_id "(jg[0-9]+)\\.t1".*', "\\1", attr)]; gtf <- gtf[tx %in% unlist(cand$models)]
gtf[, gene := tx]; for (m in names(merge_models)) gtf[tx %in% merge_models[[m]], gene := m]
sj <- fread(file.path(B, "RNA/files/star_sj_pooled.tsv.gz"), col.names = c("chr", "start", "end", "strand", "uniq", "multi", "nlib"))[uniq >= min_sj]

# --- RNA SNPs: focal p, snpEff, frequencies ---------------------------------------------------------------------------
z <- fread(file.path(B, "files/rna_zca_snps.tsv.gz"), select = c("CHROM", "POS", "p_WA", "p_NC"))
rna <- rbindlist(lapply(seq_len(nrow(cand)), function(i) { q <- cand[i]; x <- z[CHROM == q$chr & POS >= q$gstart & POS <= q$gend]
  if (!nrow(x)) return(NULL); data.table(gene = q$gene, chr = q$chr, pos = x$POS, p = x[[paste0("p_", q$focal)]]) }))
key <- unique(paste(rna$chr, rna$pos, sep = "\t")); ann <- list()
con <- gzfile("05_selection/transcriptomics/rnaseq_variants/files/rnaseq_snps.tsv.gz", "r"); invisible(readLines(con, 1))
repeat { l <- readLines(con, 50000); if (!length(l)) break
  h <- which(sub("^([^\t]+\t[^\t]+)\t.*$", "\\1", substr(l, 1, 40)) %in% key)
  if (length(h)) ann[[length(ann) + 1]] <- rbindlist(lapply(strsplit(l[h], "\t", fixed = TRUE), function(v) as.list(v[1:6]))) }
close(con); ann <- rbindlist(ann); setnames(ann, c("chr", "pos", "ref", "alt", "qual", "ANN")); ann[, pos := as.integer(pos)]
eff <- function(a, txs) { r <- strsplit(strsplit(a, ",", fixed = TRUE)[[1]], "|", fixed = TRUE)
  k <- which(vapply(r, function(v) length(v) > 6 && any(startsWith(v[7], txs)), logical(1)))[1]; if (is.na(k)) k <- 1
  v <- r[[k]]; c(eff = v[2], hgvs_p = if (length(v) > 10) v[11] else "") }
rna <- merge(rna, ann[, .(chr, pos, ref, alt, ANN)], by = c("chr", "pos"), all.x = TRUE)
e <- t(mapply(function(a, g) if (is.na(a)) c(eff = NA, hgvs_p = "") else eff(a, cand$models[[match(g, cand$gene)]]), rna$ANN, rna$gene))
rna[, `:=`(effect = e[, "eff"], hgvs_p = e[, "hgvs_p"], ANN = NULL, type = "RNA")]
fq <- fread("05_selection/transcriptomics/rnaseq_variants/files/rna_snps_freq.tsv.gz", select = c("CHROM", "POS", "p_IT", "p_NC", "p_WA"))
setnames(fq, c("chr", "pos", "IT", "NC", "WA")); rna <- merge(rna, fq, by = c("chr", "pos"), all.x = TRUE)

# --- RAD SNPs: focal-country ZCA p, position in the model, ALT frequency per deme -------------------------------------
zr <- fread(file.path(B, "files/baypass_snps_zca.tsv.gz"), select = c("CHROM", "POS", "pemp_C2_zca_aus", "pemp_C2_zca_usa"))
rad <- rbindlist(lapply(seq_len(nrow(cand)), function(i) { q <- cand[i]; x <- zr[CHROM == q$chr & POS >= q$gstart & POS <= q$gend]
  if (!nrow(x)) return(NULL); data.table(gene = q$gene, chr = q$chr, pos = x$POS, p = x[[if (q$focal == "WA") "pemp_C2_zca_aus" else "pemp_C2_zca_usa"]]) }))
rd <- function(f) if (file.exists(f)) fread(f, col.names = c("chr", "pos", "AC", "AN")) else NULL
ac <- rbindlist(lapply(demes, function(d) { x <- rbind(rd(file.path(AC, d, "all_sites_ac.tsv")), rd(file.path(AC, d, "x_hap_ac.tsv")))
  x[paste(chr, pos) %in% paste(rad$chr, rad$pos), .(f = sum(AC) / sum(AN)), by = .(chr, pos)][, deme := d] }))
rad <- merge(rad, dcast(ac, chr + pos ~ deme, value.var = "f"), by = c("chr", "pos"), all.x = TRUE)
vcf <- fread(cmd = "grep -v '^##' 00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.snps.vcf | cut -f1,2,4,5",
             col.names = c("chr", "pos", "ref", "alt"))
rad <- merge(rad, vcf, by = c("chr", "pos"), all.x = TRUE)
# effect: the RNA snpEff call of the same site when there is one, else from the position in the model
rad <- merge(rad, rna[, .(chr, pos, r_eff = effect, r_hgvs = hgvs_p)], by = c("chr", "pos"), all.x = TRUE)
rad[, region := mapply(function(g, c, p) { m <- gtf[gene == g & chr == c & start <= p & end >= p]
  if (any(m$type == "CDS")) "CDS" else if (nrow(m)) "UTR" else "intron" }, gene, chr, pos)]
rad[, `:=`(effect = fifelse(!is.na(r_eff), r_eff, fifelse(region == "CDS", "coding_unknown", region)), hgvs_p = fifelse(is.na(r_hgvs), "", r_hgvs), type = "RAD")]
rad[, c("r_eff", "r_hgvs", "region") := NULL]

cls <- function(x) fcase(is.na(x), "non-coding", grepl("missense|stop_|start_", x), "missense / stop", x == "coding_unknown", "coding, effect unknown",
                         grepl("synonymous", x), "synonymous", default = "non-coding")
snp <- rbind(rna, rad, fill = TRUE)[, `:=`(class = cls(effect), sig = p < thr)][order(gene, pos)]
fwrite(merge(snp, cand[, .(gene, peak, lit_name, focal)], by = "gene"), file.path(O, "files/candidate_snps.tsv"), sep = "\t")
pv <- merge(snp[type == "RNA" & sig & class == "missense / stop"], cand[, .(gene, peak, lit_name)], by = "gene")
fwrite(pv[, .(peak, gene, lit_name, chr, pos, ref, alt, effect, hgvs_p, row = sub("^p\\.", "", hgvs_p), p, p_IT = IT, p_NC = NC, p_WA = WA)],
       file.path(O, "files/candidate_protein_variants.tsv"), sep = "\t")
cand[, n_sig := sapply(gene, function(g) sum(snp[gene == g]$sig, na.rm = TRUE))]
message(sum(cand$n_sig > 0), " genes with a SNP at p < ", thr, "; ", sum(cand$n_sig == 0), " without")

# --- plots ------------------------------------------------------------------------------------------------------------
col <- c(`missense / stop` = "#D62728", synonymous = "#1F77B4", `coding, effect unknown` = "#E0A800", `non-coding` = "#9A9A9A")
shp <- c(RNA = 24, RAD = 21)
# bars = TRUE: the figure variant with frequency bars (Figure S10 of v2.6): gene name inside the panel, "Peak A3" as the
# title in the focal-lineage colour, no subtitle, junction width on a log10 scale of the raw read count.
gene_plot <- function(q, bars = FALSE) {
  m <- gtf[gene == q$gene]; st <- if (nrow(m)) m$strand[1] else "+"; flip <- st == "-"
  X <- function(x) if (flip) q$gend - x else x - q$gstart
  ex <- m[type == "exon"]; cds <- m[type == "CDS"]; if (!nrow(ex)) ex <- cds
  ex[, `:=`(a = pmin(X(start), X(end)), b = pmax(X(start), X(end)))]; cds[, `:=`(a = pmin(X(start), X(end)), b = pmax(X(start), X(end)))]
  j <- sj[chr == q$chr & start >= q$gstart - 1 & end <= q$gend + 1][, `:=`(a = pmin(X(start - 1), X(end + 1)), b = pmax(X(start - 1), X(end + 1)))]
  s <- snp[gene == q$gene][, `:=`(x = X(pos), lp = -log10(p))][!is.na(lp)]
  s[, `:=`(class = factor(class, names(col)), type = factor(type, names(shp)))]
  s[, lab := fifelse(sig & class == "missense / stop" & hgvs_p != "", sub("^p\\.", "", hgvs_p), "")]
  ymax <- max(c(s$lp, 2.5)) * 1.2; yb <- -0.14 * ymax
  ggplot() +
    geom_segment(aes(x = 0, xend = q$gend - q$gstart, y = yb, yend = yb), colour = "grey40", linewidth = 0.4) +
    geom_rect(data = ex, aes(xmin = a, xmax = b, ymin = yb - 0.035 * ymax, ymax = yb + 0.035 * ymax), fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_rect(data = cds, aes(xmin = a, xmax = b, ymin = yb - 0.07 * ymax, ymax = yb + 0.07 * ymax), fill = "grey35", colour = "black", linewidth = 0.2) +
    (if (nrow(j)) geom_path(data = j[, .(x = a + (b - a) * seq(0, 1, length.out = 40), y = yb - 0.09 * ymax - 0.16 * ymax * sin(pi * seq(0, 1, length.out = 40)),
                                         r = if (bars) uniq else log10(uniq)), by = .(jid = seq_len(nrow(j)))], aes(x, y, group = jid, linewidth = r), colour = "#3F8F3A", alpha = 0.7)) +
    (if (bars) scale_linewidth(range = c(0.2, 1.4), limits = c(min_sj, 1e5), transform = "log10", breaks = 10^(1:4),
                               labels = scales::label_comma(), name = "STAR junction\n(unique reads)")
     else scale_linewidth(range = c(0.2, 1.4), limits = c(log10(min_sj), 4), name = "STAR junction\n(log10 unique reads)")) +
    geom_hline(yintercept = 2, linetype = "dashed", linewidth = 0.35, colour = "grey30") +
    (if (nrow(s)) list(geom_segment(data = s, aes(x = x, xend = x, y = yb + 0.07 * ymax, yend = lp), colour = "grey75", linewidth = 0.25),
      geom_point(data = s, aes(x, lp, fill = class, shape = type), size = 2.4, colour = "black", stroke = 0.3, show.legend = c(fill = TRUE, shape = TRUE)),
      ggrepel::geom_text_repel(data = s[lab != ""], aes(x, lp, label = lab), size = 2.5, nudge_y = 0.3, min.segment.length = 0, segment.size = 0.2, colour = "#8B0000"))) +
    scale_fill_manual(values = col, limits = names(col), name = "effect") + scale_shape_manual(values = shp, limits = names(shp), name = "SNP") +   # fixed limits: identical guides, collected once
    guides(fill = guide_legend(override.aes = list(shape = 22, size = 3.5)), shape = guide_legend(override.aes = list(fill = "white", size = 3))) +
    scale_y_continuous(limits = c(yb - 0.3 * ymax, ymax), breaks = function(l) { b <- pretty(c(0, l[2])); b[b >= 0] }) +
    labs(x = sprintf("bp from the 5' end; %s:%s-%s (%s)", q$chr, format(q$gstart, big.mark = ","), format(q$gend, big.mark = ","), st), y = "ZCA -log10 p",
         title = if (bars) paste("Peak", q$peak) else sprintf("%s  %s  %s", q$peak, q$gene, q$lit_name),
         subtitle = if (bars) NULL else sprintf("focal: %s; %d RNA and %d RAD SNPs, %d at p < 0.01", ifelse(q$focal == "WA", "WA / Australia", "NC / North America"),
                            sum(s$type == "RNA"), sum(s$type == "RAD"), sum(s$sig))) +
    theme_bw(9) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                        plot.title = element_text(face = "bold", size = 9, colour = if (startsWith(q$peak, "A")) "#5B2A93" else "#2E6B2A"),
                        plot.subtitle = element_text(size = 8)) +
    (if (bars) annotate("text", x = -Inf, y = Inf, hjust = -0.03, vjust = 1.4, size = 2.8, colour = "grey15",
                        label = sprintf("%s (%s)", sub(" \\(.*$", "", q$lit_name), q$gene)))
}
# Frequency bars of the significant SNPs (bars variant): one row of mini barplots per SNP, one bar per population (ALT
# frequency, y 0-1) filled with the population colour; RNA SNPs have IT / NC / WA (Italy / North America / Australia
# colours). SNP label coloured by effect class (abbreviated); population names once, under the last row.
cls_ab <- c(`missense / stop` = "miss.", synonymous = "syn.", `coding, effect unknown` = "unk.", `non-coding` = "nonc.")
pop_fill <- c(Spain = "#FF4040", France = "#FFB90F", Italy_A = "#FFFF00", Italy_B = "#E6E600", Australia_West = "#68228A",
              Australia_East = "#E066FF", Australia_Canberra = "#C71585", USA_Florida = "darkgreen", USA_east = "#32CD32",
              USA_midWest = "#7FFF00", IT = "#FFFF00", NC = "#66CD00", WA = "#8A2BE2")
freq_bars <- function(q) {
  s <- snp[gene == q$gene & sig == TRUE]
  s[, row := sprintf("%s %s %s%s", type, format(pos, big.mark = ","), cls_ab[class], ifelse(hgvs_p != "" & !is.na(hgvs_p), paste0(" ", sub("^p\\.", "", hgvs_p)), ""))]
  f <- rbind(melt(s[type == "RAD", c("row", "class", demes), with = FALSE], id.vars = c("row", "class"), variable.factor = FALSE),
             melt(s[type == "RNA", .(row, class, IT, NC, WA)], id.vars = c("row", "class"), variable.factor = FALSE))
  f[, `:=`(variable = factor(variable, c(demes, "IT", "NC", "WA")), row = factor(row, unique(s$row)))]
  strip_cols <- col[as.character(s$class[match(levels(f$row), s$row)])]
  ggplot(f, aes(variable, value, fill = variable)) + geom_col(width = 0.75, colour = "grey30", linewidth = 0.15) +
    ggh4x::facet_wrap2(~ row, ncol = 1, strip.position = "left",
      strip = ggh4x::strip_themed(text_y = lapply(strip_cols, function(cl) element_text(colour = cl, angle = 0, hjust = 1, size = 6.5, face = "bold")))) +
    scale_fill_manual(values = pop_fill, guide = "none") +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 1), expand = c(0, 0)) +
    scale_x_discrete(drop = FALSE, labels = c(dlab, "IT", "NC", "WA")) + labs(x = NULL, y = NULL) +
    theme_bw(7) + theme(panel.grid = element_blank(), strip.background = element_blank(), strip.placement = "outside",
                        panel.spacing.y = unit(1.8, "mm"), axis.text.y = element_text(size = 4.5),
                        axis.text.x = element_text(angle = 50, hjust = 1, colour = "grey20", size = 6.5))
}
freq_plot <- function(q) {
  s <- snp[gene == q$gene & sig == TRUE]
  s[, row := sprintf("%s %s %s%s", type, format(pos, big.mark = ","), class, ifelse(hgvs_p != "" & !is.na(hgvs_p), paste0(" ", sub("^p\\.", "", hgvs_p)), ""))]
  f <- rbind(melt(s[type == "RAD", c("row", demes), with = FALSE], id.vars = "row", variable.factor = FALSE),
             melt(s[type == "RNA", .(row, IT, NC, WA)], id.vars = "row", variable.factor = FALSE))
  f[, `:=`(variable = factor(variable, c(demes, "IT", "NC", "WA")), row = factor(row, rev(unique(s$row))))]
  ggplot(f, aes(variable, row)) + geom_tile(aes(fill = value), colour = "white") +
    geom_text(aes(label = ifelse(is.na(value), "", sprintf("%.2f", value))), size = 2.2) +
    scale_fill_gradient(low = "#F2F0F7", high = "#6A51A3", limits = c(0, 1), na.value = "grey97", name = "ALT allele\nfrequency") +
    scale_x_discrete(position = "top", drop = FALSE, labels = c(dlab, "IT", "NC", "WA")) + labs(x = NULL, y = NULL) +
    theme_minimal(8) + theme(panel.grid = element_blank(), axis.text.x.top = element_text(angle = 50, hjust = 0), axis.text.y = element_text(size = 6.5))
}
sg <- cand[n_sig > 0][order(!startsWith(peak, "A"), peak)]
rows <- lapply(seq_len(nrow(sg)), function(i) gene_plot(sg[i]) + freq_plot(sg[i]) + plot_layout(widths = c(4, 2)))
hts <- 2.3 + 0.12 * sg$n_sig
G <- wrap_plots(rows, ncol = 1, heights = hts) + plot_layout(guides = "collect") & theme(legend.position = "right")
ggsave(file.path(R, "candidates_significant.png"), G, width = 12, height = sum(hts) + 0.5, dpi = 200, bg = "white", limitsize = FALSE)
ggsave(file.path(R, "candidates_significant.pdf"), G, width = 12, height = sum(hts) + 0.5, bg = "white", limitsize = FALSE)
# --- bars variant (Figure S10, v2.6b; Lican 2026-10-24) ------------------------------------------------------------------
# Each gene is ONE ggplot drawn in cm (coord_fixed), so every gene panel and every mini barplot has the same size, the
# x ticks sit on the panel base, and each significant SNP is joined to its barplot label by a segment (effect colour,
# alpha 0.7). Labels: amino-acid change (Ser188Arg) for coding SNPs with a protein call, chr-position otherwise.
# A3 (HSP70 B2, chr5) is left out: chr5 carries the inversion haploblock, which dominates any signal there.
WG <- 7.5; HG <- 3; XT <- WG + 0.45; WT <- 2.3; XB <- XT + WT; WB <- 2.6; HB <- 0.5; GAPB <- 0.18
slot <- c(demes, "IT", "NC", "WA"); slab <- c(dlab, "IT", "NC", "WA")
gene_row <- function(q) {
  m <- gtf[gene == q$gene]; st <- if (nrow(m)) m$strand[1] else "+"; flip <- st == "-"; L <- q$gend - q$gstart
  X <- function(x) (if (flip) q$gend - x else x - q$gstart) / L * WG
  ex <- m[type == "exon"]; cds <- m[type == "CDS"]; if (!nrow(ex)) ex <- cds
  ex[, `:=`(a = pmin(X(start), X(end)), b = pmax(X(start), X(end)))]; cds[, `:=`(a = pmin(X(start), X(end)), b = pmax(X(start), X(end)))]
  j <- sj[chr == q$chr & start >= q$gstart - 1 & end <= q$gend + 1][, `:=`(a = pmin(X(start - 1), X(end + 1)), b = pmax(X(start - 1), X(end + 1)))]
  s <- snp[gene == q$gene][, `:=`(x = X(pos), lp = -log10(p))][!is.na(lp)]
  ymax <- max(c(s$lp, 3)) * 1.08; Y <- function(v) 0.95 + v / ymax * (HG - 1.15); yb <- 0.6
  s[, `:=`(y = Y(lp), class = factor(class, names(col)), type = factor(type, names(shp)))]
  sg_ <- s[sig == TRUE][order(x)]
  sg_[, lab := fifelse(class %in% c("missense / stop", "synonymous") & !is.na(hgvs_p) & hgvs_p != "", sub("^p\\.", "", hgvs_p),
                       paste0(chr, "-", format(pos, big.mark = ",")))]
  n <- nrow(sg_); sg_[, `:=`(ry = HG - (seq_len(n) - 1) * (HB + GAPB) - HB, tc = col[as.character(class)])]
  bars <- rbindlist(lapply(seq_len(n), function(i) { v <- unlist(sg_[i, intersect(slot, names(sg_)), with = FALSE])
    k <- match(names(v), slot); data.table(i = i, x0 = XB + (k - 1) / length(slot) * WB, w = WB / length(slot), y0 = sg_$ry[i],
                                           h = pmax(v, 0) * HB, pop = names(v))[!is.na(h)] }))
  yt <- pretty(c(0, ymax)); yt <- yt[yt <= ymax]; xt <- pretty(c(0, L), 4); xt <- xt[xt <= L]
  bottom <- min(0, if (n) min(sg_$ry) - 0.9 else 0)
  arc <- if (nrow(j)) j[, .(x = a + (b - a) * seq(0, 1, length.out = 40), y = yb - 0.13 - 0.38 * sin(pi * seq(0, 1, length.out = 40)), r = uniq),
                        by = .(jid = seq_len(nrow(j)))] else NULL
  lcol <- if (startsWith(q$peak, "A")) "#5B2A93" else "#2E6B2A"
  ggplot() +
    annotate("rect", xmin = 0, xmax = WG, ymin = 0, ymax = HG, fill = NA, colour = "grey30", linewidth = 0.3) +
    annotate("segment", x = 0, xend = WG, y = Y(2), yend = Y(2), linetype = "dashed", linewidth = 0.3, colour = "grey30") +
    annotate("segment", x = 0, xend = WG, y = yb, yend = yb, colour = "grey40", linewidth = 0.35) +
    geom_rect(data = ex, aes(xmin = a, xmax = b, ymin = yb - 0.06, ymax = yb + 0.06), fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_rect(data = cds, aes(xmin = a, xmax = b, ymin = yb - 0.12, ymax = yb + 0.12), fill = "grey35", colour = "black", linewidth = 0.2) +
    (if (!is.null(arc)) geom_path(data = arc, aes(x, y, group = jid, linewidth = r), colour = "#3F8F3A", alpha = 0.7)) +
    geom_segment(data = s, aes(x = x, xend = x, y = yb + 0.12, yend = y), colour = "grey75", linewidth = 0.25) +
    # SNP -> barplot label
    (if (n) geom_segment(data = sg_, aes(x = x, xend = XT - 0.05, y = y, yend = ry + HB / 2, colour = I(tc)), alpha = 0.7, linewidth = 0.3)) +
    geom_point(data = s, aes(x, y, fill = class, shape = type), size = 2, colour = "black", stroke = 0.3) +
    # invisible points with every effect and SNP type, so all rows carry identical legends and patchwork collects one
    geom_point(data = data.frame(x = 0, y = 0, class = factor(names(col), names(col)), type = factor(rep(names(shp), 2), names(shp))),
               aes(x, y, fill = class, shape = type), size = 0, stroke = 0) +
    # axes drawn by hand: ticks on the panel edges
    annotate("segment", x = 0, xend = -0.08, y = Y(yt), yend = Y(yt), linewidth = 0.3, colour = "grey30") +
    annotate("text", x = -0.13, y = Y(yt), label = yt, hjust = 1, size = 2.2, colour = "grey20") +
    annotate("text", x = -0.75, y = (Y(0) + HG) / 2, label = "ZCA -log10 p", angle = 90, size = 2.5) +
    annotate("segment", x = xt / L * WG, xend = xt / L * WG, y = 0, yend = -0.08, linewidth = 0.3, colour = "grey30") +
    annotate("text", x = xt / L * WG, y = -0.13, label = format(xt, big.mark = ","), vjust = 1, size = 2.2, colour = "grey20") +
    annotate("text", x = WG / 2, y = -0.5, size = 2.4, vjust = 1,
             label = sprintf("bp from the 5' end; %s:%s-%s (%s)", q$chr, format(q$gstart, big.mark = ","), format(q$gend, big.mark = ","), st)) +
    annotate("text", x = 0.08, y = HG - 0.12, hjust = 0, vjust = 1, size = 2.4, colour = "grey15",
             label = sprintf("%s (%s)", sub(" \\(.*$", "", q$lit_name), q$gene)) +
    annotate("text", x = -1, y = HG + 0.2, hjust = 0, vjust = 0, size = 2.9, fontface = "bold", colour = lcol, label = paste("Peak", q$peak)) +
    # mini barplots: one box per significant SNP, ALT frequency 0-1 per population
    (if (n) list(
      geom_text(data = sg_, aes(XT, ry + HB / 2, label = lab, colour = I(tc)), hjust = 0, size = 2.2, fontface = "bold"),
      annotate("rect", xmin = XB, xmax = XB + WB, ymin = sg_$ry, ymax = sg_$ry + HB, fill = NA, colour = "grey40", linewidth = 0.25),
      geom_rect(data = bars, aes(xmin = x0 + 0.12 * w, xmax = x0 + 0.88 * w, ymin = y0, ymax = y0 + h, fill = I(pop_fill[pop])), colour = "grey30", linewidth = 0.1),
      annotate("text", x = XB + (seq_along(slot) - 0.5) / length(slot) * WB, y = min(sg_$ry) - 0.06, label = slab, angle = 55,
               hjust = 1, vjust = 1, size = 1.8, colour = "grey20"))) +
    scale_fill_manual(values = col, limits = names(col), name = "effect", labels = c("missense / stop", "synonymous", "coding, unknown", "non-coding")) +
    scale_shape_manual(values = shp, limits = names(shp), name = "SNP") +
    scale_linewidth(range = c(0.2, 1.4), limits = c(min_sj, 1e5), transform = "log10", breaks = 10^(1:4), labels = scales::label_comma(),
                    name = "STAR junction\n(unique reads)") +
    guides(fill = guide_legend(override.aes = list(shape = 22, size = 3, stroke = 0.3), ncol = 1, order = 2),
           shape = guide_legend(override.aes = list(fill = "white", size = 2.5, stroke = 0.3), ncol = 1, order = 1),
           linewidth = guide_legend(ncol = 1, order = 3)) +
    coord_fixed(xlim = c(-1.05, XB + WB + 0.05), ylim = c(min(bottom, -0.9), HG + 0.55), expand = FALSE, clip = "off") +
    theme_void(8) + theme(plot.margin = margin(2, 2, 2, 2))
}
sg_b <- sg[gene != "jg12926"]   # A3 HSP70 B2 (chr5 haploblock) out of Figure S10
rows_b <- lapply(seq_len(nrow(sg_b)), function(i) gene_row(sg_b[i]) +
  (if (i > 1) guides(fill = "none", shape = "none", linewidth = "none")))   # one legend set, from the first row
hts_b <- vapply(rows_b, function(g) diff(g$coordinates$limits$y), 0)
Gb <- wrap_plots(rows_b, ncol = 1, heights = hts_b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.direction = "vertical", legend.title = element_text(size = 8),
        legend.text = element_text(size = 7))
for (e in c("png", "svg")) ggsave(file.path(R, paste0("candidates_significant_bars.", e)), Gb, width = 14, height = sum(hts_b) + 3.2,
                                  units = "cm", dpi = 400, bg = "white", limitsize = FALSE, device = if (e == "svg") svglite::svglite else NULL)
for (i in which(cand$n_sig == 0)) { q <- cand[i]; nm <- substr(gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", q$lit_name)), 1, 40)
  ggsave(file.path(NS, sprintf("%s_%s_%s.png", gsub(", ", "-", q$peak), q$gene, nm)), gene_plot(q), width = 8, height = 3.4, dpi = 200, bg = "white") }
print(sg[, .(peak, gene, lit_name, n_sig)])
message("rna_candidates_structures.R completed successfully: ", nrow(sg), " genes stacked, ", sum(cand$n_sig == 0), " in no_significant_snps/")
