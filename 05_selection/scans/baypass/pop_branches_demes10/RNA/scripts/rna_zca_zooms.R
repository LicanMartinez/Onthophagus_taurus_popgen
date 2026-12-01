# rna_zca_zooms.R  Zooms of the RNA-seq ZCA (rna_zca_manhattan.R): at every RNA local-score peak (RA1.., RN1..) and at
# every RAD ZCA peak window (A1.., N1.., A4b; files/c2only/c2_peak_curation.tsv, zoom_extra.tsv), three tracks on one
# x axis: RNA ZCA E[z^2] per SNP of the focal population (WA for Australia, NC for North America; red = p < 0.001),
# the RNA local score per unit (gene / 1 kb tag; line, 95 / 99 % units as filled points), and the gene models (names
# from the OT2 / ecdysozoa best hits; bold red = literature family). Shaded = the RNA peak span or the RAD window.
# Window = the shaded interval +- 0.3 Mb.
# Inputs:  ../files/rna_zca_snps.tsv.gz ; RNA/files/{rna_zca_units.tsv.gz, rna_zca_localscore_null.tsv, rna_zca_peaks.tsv} ;
#          ../files/c2only/{c2_peak_curation, zoom_extra}.tsv ; shared_files/genes/genes.tsv ; go.rds ; literature_gene_list.tsv
# Outputs: RNA/zooms/<id>_<chr>_<label>.png and zooms.pdf
# Run from the repo root (after rna_zca_manhattan.R): Rscript 05_selection/scans/baypass/pop_branches_demes10/RNA/scripts/rna_zca_zooms.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
B <- "05_selection/scans/baypass/pop_branches_demes10"; O <- file.path(B, "RNA"); Z <- file.path(O, "zooms")
dir.create(Z, showWarnings = FALSE); unlink(list.files(Z, full.names = TRUE)); pad <- 0.3e6
foc <- c(Australia = "WA", `North America` = "NC"); rad_lin <- c(zca_aus = "Australia", zca_usa = "North America")
tier_col <- c(`99 %` = "#C00000", `95 %` = "#E07000")
snp <- fread(file.path(B, "files/rna_zca_snps.tsv.gz"), select = c("CHROM", "POS", "z2_WA", "z2_NC", "p_WA", "p_NC"))
un <- fread(file.path(O, "files/rna_zca_units.tsv.gz")); nl <- fread(file.path(O, "files/rna_zca_localscore_null.tsv"))
rp <- fread(file.path(O, "files/rna_zca_peaks.tsv"))
cu <- fread(file.path(B, "files/c2only/c2_peak_curation.tsv"), encoding = "UTF-8")[, .(lineage, id = peak, chr, start = under_start, end = under_end, lab = window_label)]
ze <- file.path(B, "files/c2only/zoom_extra.tsv")
if (file.exists(ze)) cu <- rbind(cu, fread(ze, encoding = "UTF-8")[, .(lineage, id = peak, chr, start, end, lab = cherry_labels)])
cu[, lineage := rad_lin[lineage]]
win <- rbind(cu[, .(lineage, id, chr, start, end, lab = fifelse(is.na(lab), "", lab), kind = "RAD window")],
             rp[, .(lineage, id, chr, start, end, lab = "", kind = paste("RNA peak", tier))])
genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
d <- bh$OT2_description[match(genes$id, bh$id)]; a <- bh$ecdy_description[match(genes$id, bh$id)]
uninf <- function(x) is.na(x) | x == "" | grepl("^uncharacterized|^LOW QUALITY|^Uncharacterized|^Putative uncharacterized", x)
genes[, full := sub(" isoform X\\d+$", "", fifelse(!uninf(d), d, fifelse(!uninf(a), a, NA_character_)))]
te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
lit <- fread("05_selection/candidates_curation/files/literature_gene_list.tsv")
genes[, is_fam := !is.na(full) & !grepl(te, full) & sapply(paste(d, a), function(x) any(vapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE), logical(1))))]
genes[, label := ifelse(nchar(full) > 40, paste0(substr(full, 1, 38), "..."), full)]
th <- theme_bw(10) + theme(panel.grid.minor = element_blank(), legend.position = "none")
noX <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
files <- character(0)
for (i in seq_len(nrow(win))) { w <- win[i]; f <- foc[[w$lineage]]; lo <- max(0, w$start - pad); hi <- w$end + pad
  xs <- scale_x_continuous(limits = c(lo, hi) / 1e6, expand = c(0.01, 0), labels = function(x) sprintf("%.2f", x))
  core <- annotate("rect", xmin = w$start / 1e6, xmax = w$end / 1e6, ymin = -Inf, ymax = Inf, fill = "#C00000", alpha = 0.1)
  s <- snp[CHROM == w$chr & POS >= lo & POS <= hi, .(x = POS / 1e6, y = get(paste0("z2_", f)), sig = get(paste0("p_", f)) < 0.001)]
  n <- nl[chr == w$chr]; u <- un[chr == w$chr & pos >= lo & pos <= hi][order(pos)]
  u[, `:=`(x = pos / 1e6, y = get(paste0("ls_", f)))][, tier := fifelse(y > n$thr99, "99 %", fifelse(y > n$thr95, "95 %", NA_character_))]
  p1 <- ggplot(s, aes(x, y)) + core + geom_point(data = s[sig == FALSE], colour = "grey45", size = 0.8) +
    geom_point(data = s[sig == TRUE], colour = "red", size = 1.4) + xs + labs(y = sprintf("RNA ZCA E[z²]\n(%s, per SNP)", f),
    title = sprintf("%s  %s:%.2f-%.2f Mb  [%s]%s", w$id, w$chr, w$start / 1e6, w$end / 1e6, w$kind, ifelse(w$lab != "", paste0("  ", w$lab), ""))) +
    th + noX + theme(plot.title = element_text(size = 9, face = "bold", colour = if (w$lineage == "Australia") "#5B2A93" else "#2E6B2A"))
  p2 <- ggplot(u, aes(x, y)) + core + geom_hline(yintercept = c(n$thr95, n$thr99), linetype = c("dotted", "dashed"), colour = c("#E07000", "#C00000"), linewidth = 0.3) +
    geom_line(colour = "#2F5F88", linewidth = 0.4) + geom_point(data = u[is.na(tier)], colour = "#2F5F88", size = 0.8) +
    geom_point(data = u[!is.na(tier)], aes(fill = tier), shape = 21, colour = "black", stroke = 0.3, size = 2.2) +
    scale_fill_manual(values = tier_col) + xs + labs(y = "RNA ZCA local score\n(per gene / tag)") + th + noX
  gw <- genes[chr == w$chr & end >= lo & start <= hi][order(start)]; gw[, y := -rep_len(1:3, .N)]
  gw[, inside := end >= w$start & start <= w$end]
  gl <- gw[!is.na(label) & (inside | is_fam)][, xm := pmin(pmax((start + end) / 2, lo), hi) / 1e6]
  p3 <- ggplot(gw) + core + geom_segment(aes(x = pmax(start, lo) / 1e6, xend = pmin(end, hi) / 1e6, y = y, yend = y),
                                         colour = ifelse(is.na(gw$full), "grey78", "grey25"), linewidth = 2.5) +
    ggrepel::geom_text_repel(data = gl, aes(xm, y - 0.3, label = label), colour = ifelse(gl$is_fam, "#C00000", "black"),
      fontface = ifelse(gl$is_fam, "bold", "plain"), size = 2.4, angle = 90, hjust = 1, direction = "x", nudge_y = -1.5,
      ylim = c(-Inf, -4), segment.size = 0.2, segment.colour = "grey65", max.overlaps = 40) +
    xs + scale_y_continuous(limits = c(-24, 0), breaks = NULL) + labs(x = sprintf("Position on %s (Mb)", w$chr), y = "genes") + th
  g <- p1 / p2 / p3 + plot_layout(heights = c(1.1, 0.9, 1.6))
  fn <- file.path(Z, sprintf("%s_%s_%s.png", w$id, w$chr, substr(gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", w$kind)), 1, 20)))
  ggsave(fn, g, width = 7, height = 7.5, dpi = 200, bg = "white"); files <- c(files, fn) }
o <- order(!grepl("^A", basename(files)), grepl("^R", basename(files)), substr(basename(files), 1, 2),
           as.integer(sub("^R?[AN]([0-9]+).*", "\\1", basename(files))), basename(files))
pdf(file.path(Z, "zooms.pdf"), width = 8.27, height = 11.69)
for (f in files[o]) { grid::grid.newpage(); grid::grid.raster(png::readPNG(f), y = 0.97, width = grid::unit(0.94, "npc"), vjust = 1) }
invisible(dev.off()); message("rna_zca_zooms.R completed successfully: ", length(files), " zooms")
