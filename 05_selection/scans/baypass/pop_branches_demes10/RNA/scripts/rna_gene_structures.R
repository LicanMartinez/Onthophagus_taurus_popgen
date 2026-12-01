# rna_gene_structures.R  Gene diagrams for the genes inside the RAD ZCA peak windows (files/c2only/c2_peak_curation.tsv
# and zoom_extra.tsv) that hold an RNA-seq SNP in the genomic top 0.1 % of the focal country's ZCA E[z^2] (rna_zca.R;
# WA for Australia, NC for North America).
# Genes drawn: an RNA SNP at p < 0.01 in the focal population, or a literature family (JHAMT, esterases, KICSTOR, ...).
# Per gene model (genes.tsv ids are transcripts, jg*.t1): its structure (Otau3.gtf: CDS tall boxes, UTRs short boxes, introns as lines), the
# splice junctions seen in the RNA-seq (STAR SJ.out.tab of the 26 mapped libraries pooled on CCAD; arcs above the
# model, width ~ log unique reads, only junctions with >= 3 unique reads), and every RNA SNP of the gene as a lollipop
# at -log10 p of the focal ZCA, coloured by its snpEff effect on that transcript (rnaseq_variants call_var.sbatch, ANN):
# missense, synonymous, stop / start, splice region, UTR, intron, flanking. Black outline = p < 0.001; missense SNPs at
# p < 0.01 are labelled with their amino-acid change. Minus-strand genes are drawn 5' -> 3' left to right.
# Inputs:  ../files/{rna_zca_snps.tsv.gz, c2only/c2_peak_curation.tsv, c2only/zoom_extra.tsv} ; RNA/files/star_sj_pooled.tsv.gz
#          (chr, intron start, intron end, strand, unique reads, multi reads, n libraries) ; genome_annotation/Otau3.gtf ;
#          transcriptomics/rnaseq_variants/files/rnaseq_snps.tsv.gz (ANN, streamed) ; go.rds
# Outputs: RNA/gene_structures/<peak>_<gene>_<name>.png and gene_structures.pdf ; RNA/files/rna_peak_gene_snps.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/RNA/scripts/rna_gene_structures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
B <- "05_selection/scans/baypass/pop_branches_demes10"; O <- file.path(B, "RNA"); G <- file.path(O, "gene_structures")
dir.create(G, showWarnings = FALSE); unlink(list.files(G, full.names = TRUE))
foc <- c(zca_aus = "WA", zca_usa = "NC"); thr_s <- 0.001; thr_c <- 0.01; min_sj <- 3

cu <- fread(file.path(B, "files/c2only/c2_peak_curation.tsv"), encoding = "UTF-8")[, .(lineage, peak, chr, start = under_start, end = under_end)]
ze <- file.path(B, "files/c2only/zoom_extra.tsv"); if (file.exists(ze)) cu <- rbind(cu, fread(ze, encoding = "UTF-8")[, .(lineage, peak, chr, start, end)])
genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
genes[, desc := fifelse(is.na(bh$OT2_description[match(id, bh$id)]), bh$ecdy_description[match(id, bh$id)], bh$OT2_description[match(id, bh$id)])]
# doublesex is one gene split in two models (jg10020 + jg10022, joined by a STAR junction): drawn as one, under the first id
merge_models <- list(jg10020.t1 = c("jg10020.t1", "jg10022.t1"))
for (m in names(merge_models)) { k <- genes$id %in% merge_models[[m]]
  genes[id == m, `:=`(start = min(genes$start[k]), end = max(genes$end[k]), desc = paste0(desc, " (", paste(sub("\\.t1$", "", merge_models[[m]]), collapse = " + "), ", merged)"))]
  genes <- genes[!(id %in% setdiff(merge_models[[m]], m))] }
z <- fread(file.path(B, "files/rna_zca_snps.tsv.gz"), select = c("CHROM", "POS", "z_WA", "z_NC", "p_WA", "p_NC"))
# literature families (candidates_curation, as c2_zooms.R): such genes are drawn whenever they hold RNA SNPs
lit <- fread("05_selection/candidates_curation/files/literature_gene_list.tsv")
te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
genes[, is_fam := !is.na(desc) & !grepl(te, desc) & sapply(desc, function(x) any(vapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE), logical(1))))]

# RAD SNPs (demes10 ZCA of the peak's country, genomic empirical p) drawn with the RNA SNPs, as triangles
rad <- fread(file.path(B, "files/baypass_snps_zca.tsv.gz"), select = c("CHROM", "POS", "pemp_C2_zca_aus", "pemp_C2_zca_usa"))
gq <- rbindlist(lapply(seq_len(nrow(cu)), function(i) { p <- cu[i]; f <- foc[[p$lineage]]
  g <- genes[chr == p$chr & end >= p$start & start <= p$end]
  rbindlist(lapply(seq_len(nrow(g)), function(j) { x <- z[CHROM == g$chr[j] & POS >= g$start[j] & POS <= g$end[j]]
    r <- rad[CHROM == g$chr[j] & POS >= g$start[j] & POS <= g$end[j]][[paste0("pemp_C2_", p$lineage)]]
    if (!g$is_fam[j] && (!nrow(x) || min(x[[paste0("p_", f)]]) >= thr_c) && (!length(r) || min(r) >= thr_s)) return(NULL)
    data.table(peak = p$peak, lineage = p$lineage, focal = f, gene = g$id[j], chr = g$chr[j], gstart = g$start[j], gend = g$end[j], desc = g$desc[j]) })) }))
sel <- rbindlist(lapply(seq_len(nrow(gq)), function(k) { q <- gq[k]; x <- z[CHROM == q$chr & POS >= q$gstart & POS <= q$gend]
  if (!nrow(x)) return(NULL); cbind(q, data.table(pos = x$POS, p = x[[paste0("p_", q$focal)]], z = x[[paste0("z_", q$focal)]])) }))
rsel <- rbindlist(lapply(seq_len(nrow(gq)), function(k) { q <- gq[k]; x <- rad[CHROM == q$chr & POS >= q$gstart & POS <= q$gend]
  if (!nrow(x)) return(NULL); data.table(peak = q$peak, gene = q$gene, pos = x$POS, p = x[[paste0("pemp_C2_", q$lineage)]]) }))
message(sprintf("%d genes in the peak windows with an RNA SNP at p < 0.01, a RAD SNP at p < 0.001 or a literature family (%d RNA, %d RAD SNPs)",
                uniqueN(gq$gene), nrow(sel), nrow(rsel)))

# --- snpEff ANN of those SNPs, streamed from the 1 GB table (only the first 6 columns are kept) -------------------
key <- unique(paste(sel$chr, sel$pos, sep = "\t")); ann <- list()
con <- gzfile("05_selection/transcriptomics/rnaseq_variants/files/rnaseq_snps.tsv.gz", "r"); invisible(readLines(con, 1))
repeat { l <- readLines(con, 50000); if (!length(l)) break
  k <- sub("^([^\t]+\t[^\t]+)\t.*$", "\\1", substr(l, 1, 40)); h <- which(k %in% key)
  if (length(h)) ann[[length(ann) + 1]] <- rbindlist(lapply(strsplit(l[h], "\t", fixed = TRUE), function(v) as.list(v[1:6]))) }
close(con); ann <- rbindlist(ann); setnames(ann, c("chr", "pos", "ref", "alt", "qual", "ANN")); ann[, pos := as.integer(pos)]
# the annotation of the transcript (genes.tsv ids are transcripts; else the first one listed)
eff <- function(a, tx) { r <- strsplit(strsplit(a, ",", fixed = TRUE)[[1]], "|", fixed = TRUE)
  k <- which(vapply(r, function(v) length(v) > 6 && grepl(tx, v[7], fixed = TRUE), logical(1)))[1]; if (is.na(k)) k <- 1
  v <- r[[k]]; c(eff = v[2], hgvs_c = if (length(v) > 9) v[10] else "", hgvs_p = if (length(v) > 10) v[11] else "") }
sel <- merge(sel, ann[, .(chr, pos, ref, alt, ANN)], by = c("chr", "pos"), all.x = TRUE)
e <- t(mapply(function(a, g) if (is.na(a)) c(eff = NA, hgvs_c = "", hgvs_p = "") else eff(a, g), sel$ANN, sel$gene))
sel[, `:=`(effect = e[, "eff"], hgvs_c = e[, "hgvs_c"], hgvs_p = e[, "hgvs_p"], ANN = NULL)]
cls <- function(x) fcase(is.na(x), "not annotated", grepl("stop_|start_", x), "stop / start", grepl("missense", x), "missense",
  grepl("splice", x), "splice region", grepl("synonymous", x), "synonymous", grepl("UTR", x), "UTR", grepl("intron", x), "intron",
  default = "flanking")
sel[, class := cls(effect)]
# four colour groups shared with RNA_candidatesOnly: red missense / stop, blue synonymous, grey non-coding
grp <- function(x) fcase(x %in% c("missense", "stop / start"), "missense / stop", x == "synonymous", "synonymous", default = "non-coding")
fwrite(sel[order(peak, gene, pos)], file.path(O, "files/rna_peak_gene_snps.tsv"), sep = "\t")
print(sel[p < thr_s, .N, by = .(peak, gene, class)][order(peak, gene)])

# --- gene models and junctions --------------------------------------------------------------------------------------
gl <- readLines("00_shared_preProcessingAndAnalysis/01_data/genome_annotation/Otau3.gtf")
gl <- gl[!startsWith(gl, "#") & grepl("\t(exon|CDS)\t", gl) & grepl(paste(unique(c(gq$gene, unlist(merge_models))), collapse = "|"), gl)]
gtf <- fread(text = gl, sep = "\t", header = FALSE, quote = "", col.names = c("chr", "src", "type", "start", "end", "score", "strand", "frame", "attr"))
gtf[, tx := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
for (m in names(merge_models)) gtf[tx %in% merge_models[[m]], tx := m]
gtf <- gtf[type %in% c("exon", "CDS") & tx %in% unique(gq$gene)]
sj <- fread(file.path(O, "files/star_sj_pooled.tsv.gz"), col.names = c("chr", "start", "end", "strand", "uniq", "multi", "nlib"))
eff_col <- c(`missense / stop` = "#D62728", synonymous = "#1F77B4", `non-coding` = "#9A9A9A")
files <- character(0)
for (k in seq_len(nrow(u <- unique(gq)))) { q <- u[k]
  s <- sel[gene == q$gene & peak == q$peak]; m <- gtf[tx == q$gene]
  if (!nrow(s)) s <- data.table(pos = integer(0), p = numeric(0), class = character(0), hgvs_p = character(0))
  rs <- rsel[gene == q$gene & peak == q$peak]
  st <- if (nrow(m)) m$strand[1] else "+"; flip <- st == "-"
  X <- function(x) if (flip) q$gend - x else x - q$gstart   # 5' -> 3' coordinate in bp from the gene start
  ex <- m[type == "exon"]; cds <- m[type == "CDS"]
  if (!nrow(ex)) ex <- cds
  ex[, `:=`(a = pmin(X(start), X(end)), b = pmax(X(start), X(end)))]; cds[, `:=`(a = pmin(X(start), X(end)), b = pmax(X(start), X(end)))]
  j <- sj[chr == q$chr & start >= q$gstart - 1 & end <= q$gend + 1 & uniq >= min_sj][, `:=`(a = pmin(X(start - 1), X(end + 1)), b = pmax(X(start - 1), X(end + 1)))]
  s[, grp := factor(grp(class), names(eff_col))]; s[, x := X(pos)]; s[, lp := -log10(p)]; s[, sig := p < thr_c]
  s[, lab := fifelse(class %in% c("missense", "stop / start") & p < thr_c, sub("^p\\.", "", hgvs_p), "")]
  rs[, `:=`(x = X(pos), lp = -log10(p), sig = p < thr_c)]
  ymax <- max(c(s$lp, rs$lp, 3)) * 1.25; yb <- -0.12 * ymax   # model drawn below zero
  span <- c(0, q$gend - q$gstart)
  g <- ggplot() +
    geom_segment(aes(x = span[1], xend = span[2], y = yb, yend = yb), colour = "grey40", linewidth = 0.4) +
    geom_rect(data = ex, aes(xmin = a, xmax = b, ymin = yb - 0.03 * ymax, ymax = yb + 0.03 * ymax), fill = "grey75", colour = "grey30", linewidth = 0.2) +
    geom_rect(data = cds, aes(xmin = a, xmax = b, ymin = yb - 0.06 * ymax, ymax = yb + 0.06 * ymax), fill = "grey35", colour = "black", linewidth = 0.2) +
    # junctions as arcs of fixed depth under the model (geom_curve made long introns dive off the panel)
    (if (nrow(j)) geom_path(data = j[, .(x = a + (b - a) * seq(0, 1, length.out = 40), y = yb - 0.08 * ymax - 0.14 * ymax * sin(pi * seq(0, 1, length.out = 40)),
                                         r = log10(uniq)), by = .(jid = seq_len(nrow(j)))], aes(x, y, group = jid, linewidth = r), colour = "#3F8F3A", alpha = 0.7)) +
    scale_linewidth(range = c(0.2, 1.4), name = "junction\nlog10 reads") +
    geom_segment(data = rbind(s[, .(x, lp)], rs[, .(x, lp)]), aes(x = x, xend = x, y = yb + 0.06 * ymax, yend = lp), colour = "grey70", linewidth = 0.25) +
    geom_point(data = s, aes(x, lp, fill = grp, shape = "RNA"), size = 2.4, colour = "black", stroke = 0.3) +
    (if (nrow(rs)) geom_point(data = rs, aes(x, lp, shape = "RAD"), fill = "#9A9A9A", size = 2.4, colour = "black", stroke = 0.3)) +
    scale_shape_manual(values = c(RNA = 24, RAD = 21), limits = c("RNA", "RAD"), name = "SNP") +
    ggrepel::geom_text_repel(data = s[lab != ""], aes(x, lp, label = lab), size = 2.6, nudge_y = 0.25, min.segment.length = 0, segment.size = 0.2, colour = "#8B0000") +
    geom_hline(yintercept = 2, linetype = "dashed", linewidth = 0.35, colour = "grey30") +
    scale_fill_manual(values = eff_col, limits = names(eff_col), name = "effect (RNA, snpEff)") +
    guides(fill = guide_legend(override.aes = list(shape = 22, size = 3.5))) +
    scale_y_continuous(limits = c(yb - 0.3 * ymax, ymax), breaks = function(l) pretty(c(0, l[2]))[pretty(c(0, l[2])) >= 0]) +
    labs(x = sprintf("Position from the 5' end (bp); %s:%s-%s (%s strand)", q$chr, format(q$gstart, big.mark = ","), format(q$gend, big.mark = ","), st),
         y = sprintf("ZCA -log10 p\n(triangles RNA, %s; circles RAD, %s)", q$focal, ifelse(q$lineage == "zca_aus", "Australia", "North America")),
         title = sprintf("%s  %s  %s", q$peak, q$gene, ifelse(is.na(q$desc), "no annotation", sub(" isoform X\\d+$", "", q$desc))),
         subtitle = sprintf("%d RNA / %d RAD SNPs (RAD effect not annotated); %d / %d at p < 0.01; %d junctions >= %d reads",
                            nrow(s), nrow(rs), sum(s$sig), sum(rs$sig), nrow(j), min_sj)) +
    theme_bw(10) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                         plot.title = element_text(face = "bold", size = 10, colour = if (q$lineage == "zca_aus") "#5B2A93" else "#2E6B2A"))
  nm <- substr(gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", ifelse(is.na(q$desc), "noannot", q$desc))), 1, 40)
  f <- file.path(G, sprintf("%s_%s_%s.png", q$peak, q$gene, nm)); ggsave(f, g, width = 8, height = 4, dpi = 200, bg = "white"); files <- c(files, f)
}
# all diagrams in one PDF, in peak order
o <- order(substr(basename(files), 1, 1) == "N", as.integer(sub("^[AN]([0-9]+).*", "\\1", basename(files))), basename(files))
pdf(file.path(G, "gene_structures.pdf"), width = 8, height = 4)
for (f in files[o]) { grid::grid.newpage(); grid::grid.raster(png::readPNG(f)) }
invisible(dev.off())
message("rna_gene_structures.R completed successfully: ", length(files), " genes")
