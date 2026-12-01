# c2_zooms.R  One zoom per C2-only peak of the canonical set (the triangles of c2_panel.R): C2 per SNP and the C2 local
# score per RAD tag stacked on one x axis, with the gene models below. Peaks = canonical (99 %), suggestive (95 %) and
# the 90 % excursions (c2_panel.R); stack-only peaks are not drawn.
# Shaded interval = the hand-curated "under peak" zone and id of c2_peak_curation.tsv (Lican's review of the zooms);
# a peak not in that table falls back to its automatic id and +-100 kb core. Window = +-OT_ZOOM_HALF Mb (default 0.5)
# around the centre of the shaded interval.
# Gene track: names from OT2 / ecdysozoa best hits (transposons and repeats dropped, at most OT_ZOOM_MAXLAB, the
# literature-picked genes and those nearest the peak first), at 45 degrees; black = inside the shaded interval, grey =
# outside, bold red = matches a literature family (candidates_curation/files/literature_gene_list.tsv; also the g# keys
# of the combined panel). Gene bars: dark grey = informative annotation, light grey = none.
# Inputs:  baypass/pop_contrasts/files/baypass_snps.tsv.gz ; baypass/pop_contrasts/files/c2only/{c2_peaks,c2_tags,c2_localscore_null,
#          c2_p90_excursions,c2_peak_curation}.tsv(.gz) ; shared_files/genes/genes.tsv ; go.rds
# Outputs: baypass/pop_contrasts/c2only_zooms/<Aus|NA>_<chr>_<peak>_<picked genes or nearest gene>.png (per-peak review zooms);
#          baypass/pop_contrasts/c2only_zooms_panel.png (9 curated peaks, manhattan style, annotated genes keyed g1, g2, ...)
#          and c2only_zooms_gene_key.tsv (every gene under each peak, keys <peak>_g<n> for the annotated ones)
# Run from the repo root (after c2_panel.R): Rscript 05_selection/scans/baypass/shared_scripts/c2_zooms.R

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
set <- Sys.getenv("OT_C2_SET", "demes9"); half <- as.numeric(Sys.getenv("OT_ZOOM_HALF", "0.5")) * 1e6
max_lab <- as.integer(Sys.getenv("OT_ZOOM_MAXLAB", "25"))
# variant (as c2_panel.R): OT_C2_RUN + OT_C2_EXTRA + OT_C2_BP -> zooms of the extra contrasts' 99 % and 95 % peaks only,
# in c2only_zooms_<run>/ (no curation, no combined panel)
run <- Sys.getenv("OT_C2_RUN", ""); ext <- strsplit(Sys.getenv("OT_C2_EXTRA", ""), ",")[[1]]
OUT <- Sys.getenv("OT_C2_OUT", ""); out_dir <- function(...) if (nzchar(OUT)) file.path(OUT, ...) else bp_dir(set, ...)   # OT_C2_OUT: output root (pop_branches)
F <- if (nzchar(OUT)) out_dir("files/c2only") else bp_dir(set, "files/c2only", if (nzchar(run)) file.path("robustness", run) else "")
# OT_C2_ACC: the zoom directory goes inside this accessory subdir of the output root; OT_LS_LINE=1: local score as a line
acc <- Sys.getenv("OT_C2_ACC", ""); ls_line <- Sys.getenv("OT_LS_LINE", "") == "1"
od <- out_dir(file.path(acc, paste0("c2only_zooms", if (nzchar(run)) paste0("_", run) else ""))); dir.create(od, showWarnings = FALSE, recursive = TRUE)
# OT_ZOOM_COMBINED=1: no per-peak files; one figure of the peaks with a literature-family gene (Figure S9 of v2.6)
comb <- Sys.getenv("OT_ZOOM_COMBINED", "") == "1"
if (!comb) unlink(list.files(od, pattern = "\\.png$", full.names = TRUE))   # ids and names change with the curation
bp <- read.delim(gzfile(Sys.getenv("OT_C2_BP", bp_dir(set, "files/baypass_snps.tsv.gz"))), colClasses = c(CHROM = "character"))
bp <- bp[!(bp$comp == "chr5" & bp$omega == "chr5"), ]
tg <- read.delim(gzfile(file.path(F, "c2_tags.tsv.gz")), colClasses = c(chr = "character"))
nl <- read.delim(file.path(F, "c2_localscore_null.tsv"), colClasses = c(chr = "character"))
pk <- read.delim(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character"))
pk <- pk[!is.na(pk$peak) & pk$set != "stack only", ]
pk$tier <- ifelse(pk$set == "canonical (local score 99 %)", "99 %", "95 %"); pk$mid <- (pk$start + pk$end) / 2
y9 <- read.delim(file.path(F, "c2_p90_excursions.tsv"), colClasses = c(chr = "character"))
pk <- rbind(pk[, c("lineage", "peak", "chr", "core_start", "core_end", "tier", "mid")],
            data.frame(y9[, c("lineage", "peak", "chr", "core_start", "core_end")], tier = "90 %", mid = y9$pos))
if (length(ext)) pk <- pk[pk$lineage %in% ext & pk$tier != "90 %", ]
pk$id <- pk$peak; pk$us <- pk$core_start; pk$ue <- pk$core_end; pk$cherry <- ""; pk$cherry_lab <- ""
cf <- file.path(F, "c2_peak_curation.tsv")
if (file.exists(cf)) {
  cur <- read.delim(cf, colClasses = c(chr = "character"), stringsAsFactors = FALSE, fileEncoding = "UTF-8"); i <- match(pk$peak, cur$auto_id); k <- !is.na(i)
  pk$id[k] <- cur$peak[i[k]]; pk$us[k] <- cur$under_start[i[k]]; pk$ue[k] <- cur$under_end[i[k]]
  pk$cherry[k] <- cur$cherry_genes[i[k]]; pk$cherry_lab[k] <- cur$cherry_labels[i[k]]
}
# OT_ZOOM_EXTRA = TSV of extra zoom windows inside an existing excursion (lineage, peak, chr, start, end, tier,
# cherry_genes, cherry_labels), e.g. a second gene cluster across a centromere from the excursion's maximum
ze <- Sys.getenv("OT_ZOOM_EXTRA", "")
if (nzchar(ze)) { x <- read.delim(ze, colClasses = c(chr = "character"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  pk <- rbind(pk, data.frame(lineage = x$lineage, peak = x$peak, chr = x$chr, core_start = x$start, core_end = x$end, tier = x$tier,
                             mid = (x$start + x$end) / 2, id = x$peak, us = x$start, ue = x$end, cherry = x$cherry_genes, cherry_lab = x$cherry_labels)) }
genes <- read.delim("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
desc <- bh$OT2_description[match(genes$id, bh$id)]; alt <- bh$ecdy_description[match(genes$id, bh$id)]
uninf <- function(x) is.na(x) | x == "" | grepl("^uncharacterized|^LOW QUALITY|^Uncharacterized|^Putative uncharacterized", x)
genes$full <- sub(" isoform X\\d+$", "", ifelse(!uninf(desc), desc, ifelse(!uninf(alt), alt, NA)))
# short names so they fit without cutting: common long words abbreviated, then cut at 45 characters
abbr <- c("^probable |^putative |^protein " = "", "juvenile hormone" = "JH",          "complex protein" = "complex", "complex component" = "complex comp.", "domain[- ]containing protein" = "domain prot.",
          "transcription factor" = "TF", "homolog" = "hom.", "mitochondrial" = "mito.", "family member" = "member",
          "serine protease" = "Ser protease", "receptor" = "rec.", "subunit" = "sub.")
sh <- genes$full; for (r in names(abbr)) sh <- gsub(r, abbr[[r]], sh, ignore.case = TRUE)
genes$label <- ifelse(nchar(sh) > 45, paste0(substr(sh, 1, 43), "..."), sh)
# literature families (candidates_curation, same match as c2_peaks.R / d14_peak_genes.R): matched genes in bold red
lit <- read.delim("05_selection/candidates_curation/files/literature_gene_list.tsv", stringsAsFactors = FALSE)
te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
dd <- paste(desc, alt); tel <- grepl(te, desc) | grepl(te, alt)
genes$fam <- vapply(dd, function(x) paste(lit$family[vapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE), logical(1))], collapse = "; "), "")
genes$fam[tel] <- ""; genes$is_fam <- nzchar(genes$fam)
fam_col <- "#C00000"

lin <- list(Australia = list(c2 = "aus_vs_italy", ab = "Aus"), `North America` = list(c2 = "usa_vs_aus", ab = "NA"))
for (e in ext) lin[[e]] <- list(c2 = e, ab = e)
tier_col <- c(`99 %` = "#C00000", `95 %` = "#E07000", `90 %` = "#E8B800")
th <- theme_bw(11) + theme(panel.grid.minor = element_blank(), legend.position = "none")
noX <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())

# OT_ZOOM_RNA = TSV of RNA-seq SNPs to add as a track (lineage, chr, pos, p, gene, sig; pop_branches/scripts/rna_zca.R)
stat_lab <- Sys.getenv("OT_ZOOM_STAT", "C2")   # name of the per-SNP statistic on the y axes (e.g. "ZCA E[z²]")
rf <- Sys.getenv("OT_ZOOM_RNA", ""); rna <- if (nzchar(rf)) read.delim(rf, colClasses = c(chr = "character", gene = "character")) else NULL
rna_lab <- gsub("\\n", "\n", Sys.getenv("OT_ZOOM_RNA_LAB", "RNA-seq\\n-log10 p"), fixed = TRUE)
zp <- list(); keyt <- list()
for (i in seq_len(nrow(pk))) {
  p <- pk[i, ]; s <- lin[[p$lineage]]; ch <- p$chr; col <- tier_col[[p$tier]]
  ctr <- (p$us + p$ue) / 2; lo <- max(0, min(ctr - half, p$us - 1e5)); hi <- max(ctr + half, p$ue + 1e5)   # wide windows: whole window + 100 kb
  xs <- scale_x_continuous(limits = c(lo, hi) / 1e6, expand = c(0.01, 0), labels = function(x) sprintf("%.2f", x))
  core <- geom_rect(data = data.frame(a = p$us / 1e6, b = p$ue / 1e6), aes(xmin = a, xmax = b), ymin = -Inf, ymax = Inf,
                    fill = col, alpha = 0.12, inherit.aes = FALSE)
  c2 <- data.frame(x = bp$POS, y = bp[[paste0("C2_", s$c2)]], sig = bp[[paste0("pod999_C2_", s$c2)]] %in% TRUE)[bp$CHROM == ch, ]
  c2 <- c2[!is.na(c2$y) & c2$x >= lo & c2$x <= hi, ]
  p1 <- ggplot(c2, aes(x / 1e6, y)) + core + geom_point(colour = "grey40", size = 1.2) +
    geom_point(data = c2[c2$sig, ], colour = "red", size = 1.8) + xs + labs(y = paste(stat_lab, "per SNP")) + th + noX
  # (no title: lineage, peak id, chromosome and picked genes are in the file name; red SNP = C2 above POD 99.9 %)
  t <- tg[tg$lineage == p$lineage & tg$chr == ch & tg$pos >= lo & tg$pos <= hi, ]; n <- nl[nl$chr == ch, ]
  t$tier <- factor(ifelse(t$ls > n$thr99, "99 %", ifelse(t$ls > n$thr95, "95 %", ifelse(t$ls > n$thr90, "90 %", NA))), levels = names(tier_col))
  t <- t[order(t$pos), ]
  p2 <- ggplot(t, aes(pos / 1e6, ls)) + core +
    (if (ls_line) geom_line(colour = "grey35", linewidth = 0.4) else geom_segment(aes(xend = pos / 1e6, yend = 0), colour = "grey60", linewidth = 0.3)) +
    geom_point(data = t[is.na(t$tier), ], colour = "grey25", size = if (ls_line) 0.9 else 1.8) +
    geom_point(data = t[!is.na(t$tier), ], aes(fill = tier), shape = 21, colour = "black", stroke = 0.4, size = 2.6) +
    scale_fill_manual(values = tier_col, drop = FALSE) + xs + coord_cartesian(ylim = c(0, max(c(t$ls, 0.5)) * 1.08)) +
    labs(y = paste(stat_lab, "local score\n(per RAD tag)")) + th + noX
  gw <- genes[genes$chr == ch & genes$end >= lo & genes$start <= hi, ]; gw <- gw[order(gw$start), ]
  gw$y <- if (nrow(gw)) -rep_len(1:3, nrow(gw)) else numeric(0)
  gw$annot <- !is.na(gw$label)
  gw$inside <- gw$end >= p$us & gw$start <= p$ue
  pick <- if (nzchar(p$cherry)) strsplit(p$cherry, ";")[[1]] else character(0)
  gw$pick <- gw$inside & !is.na(gw$full) & sapply(gw$full, function(f) any(startsWith(f, pick)))
  gw$label[grepl("transpos|Transpos|domain-containing protein|^putative nuclease|^Harbinger", gw$label) & !gw$pick] <- NA
  j <- which(!is.na(gw$label)); gw$label[j[duplicated(gw$label[j]) & !gw$pick[j] & !gw$is_fam[j]]] <- NA
  j <- which(!is.na(gw$label))
  if (length(j) > max_lab) { d <- abs((gw$start[j] + gw$end[j]) / 2 - ctr) - 1e9 * (gw$pick[j] | gw$is_fam[j]) - 1e8 * gw$inside[j]
    gw$label[j[rank(d, ties.method = "first") > max_lab]] <- NA }
  # labels at 45 degrees (ggrepel only repels at multiples of 90): spread along x with a minimum gap, centred on the
  # genes they name, and joined to them by an elbow
  gl <- gw[!is.na(gw$label) & gw$inside, ]; gl$xm <- pmin(pmax((gl$start + gl$end) / 2, lo), hi) / 1e6
  gl <- gl[order(gl$xm), ]; gap <- (hi - lo) / 1e6 / (max_lab + 2)
  if (nrow(gl)) { xl <- gl$xm; for (q in seq_along(xl)[-1]) xl[q] <- max(xl[q], xl[q - 1] + gap)
    xl <- xl - (mean(xl) - mean(gl$xm)); xl <- xl - min(0, xl[1] - lo / 1e6) - max(0, xl[length(xl)] - hi / 1e6)
    gl$xl <- xl } else gl$xl <- numeric(0)
  p3 <- ggplot(gw) + core + geom_segment(aes(x = pmax(start, lo) / 1e6, xend = pmin(end, hi) / 1e6, y = y, yend = y),
                                         colour = ifelse(gw$annot, "grey25", "grey78"), linewidth = 2.5) +
    geom_segment(data = gl, aes(x = xm, xend = xm, y = y - 0.3, yend = -3.6), colour = "grey65", linewidth = 0.2) +
    geom_segment(data = gl, aes(x = xm, xend = xl, y = -3.6, yend = -4.3), colour = "grey65", linewidth = 0.2) +
    geom_text(data = gl, aes(xl, -4.4, label = label), colour = ifelse(gl$is_fam, fam_col, ifelse(gl$inside, "black", "grey55")),
              fontface = ifelse(gl$is_fam, "bold", "plain"), angle = 45, hjust = 1, vjust = 0.5, size = 2.8) +
    xs + scale_y_continuous(limits = c(-16, 0), breaks = NULL) + coord_cartesian(clip = "off") +
    labs(x = sprintf("Position on %s (Mb)", ch), y = "genes") + th
  g <- p1 / p2 / p3 + plot_layout(heights = c(1.2, 1, 1.3))
  if (!is.null(rna)) {   # OT_ZOOM_RNA: RNA-seq SNPs of the peak's lineage, -log10 p, red = sig, names of genes with a red SNP
    r <- rna[rna$lineage == p$lineage & rna$chr == ch & rna$pos >= lo & rna$pos <= hi, ]
    rl <- r[r$sig & r$gene != "", ]; rl <- rl[!duplicated(rl$gene), ]
    rl$lab <- ifelse(is.na(genes$label[match(rl$gene, genes$id)]), rl$gene, genes$label[match(rl$gene, genes$id)])
    pr <- ggplot(r, aes(pos / 1e6, -log10(p))) + core + geom_point(colour = "grey55", size = 0.8) +
      geom_point(data = r[r$sig, ], colour = "red", size = 1.4) +
      geom_text(data = rl, aes(label = lab), size = 2.2, colour = "red3", vjust = -0.6, check_overlap = TRUE) + xs +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) + labs(y = rna_lab) + th + noX
    g <- p1 / p2 / pr / p3 + plot_layout(heights = c(1.2, 1, 0.9, 1.3)) }
  tag <- if (nzchar(p$cherry_lab)) p$cherry_lab else { m <- gw[gw$inside & !is.na(gw$label), ]
    if (nrow(m)) m$label[which.min(abs((m$start + m$end) / 2 - p$mid))] else "nogene" }
  tag <- substr(gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", tag)), 1, 50)
  if (!comb) {
  ggsave(file.path(od, sprintf("%s_%s_%s_%s.png", s$ab, ch, p$id, tag)), g, width = 7, height = 6.5, dpi = 200, bg = "white")
  ggsave(file.path(od, sprintf("%s_%s_%s_%s.svg", s$ab, ch, p$id, tag)), g, width = 7, height = 6.5, bg = "white", device = svglite::svglite) }
  message(sprintf("%s %s (%s) %s: %d genes, picked %d of %d", s$ab, p$id, p$peak, ch, nrow(gw), sum(gw$pick), length(pick)))
  # --- OT_ZOOM_COMBINED: compact panel of a peak with a literature-family gene within the window +- the LD half-decay
  # of its range (25 kb Australia, 50 kb North America; ld_decay.R), as Table S6 lists "adjacent" literature genes.
  # Tracks without gaps: SNP statistic (points, alpha 0.8; red = above POD 99.9 %), local score hanging below in the
  # blues of Figure 5, genes (only literature genes labelled, abbreviated from files/c2only/gene_abbrev.tsv).
  # files/c2only/zoom_window_edits.tsv (peak, under_start, under_end) widens a shaded window for display only.
  if (comb) {
    if (grepl("b$", p$id)) next   # A6b / N4b: second windows inside A6 / N4, already in their panel
    ld <- if (p$lineage %in% c("zca_aus", "Australia")) 25e3 else 50e3
    ed <- file.path(F, "zoom_window_edits.tsv")
    if (file.exists(ed)) { e <- read.delim(ed); k <- match(p$id, e$peak)
      if (!is.na(k)) { p$us <- e$under_start[k]; p$ue <- e$under_end[k] } }
    near <- gw$is_fam & gw$end >= p$us - ld & gw$start <= p$ue + ld
    if (!any(near)) next
    ab <- read.delim(file.path(F, "gene_abbrev.tsv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    lo2 <- max(0, min(p$us, min(gw$start[near])) - 1.5e5); hi2 <- max(p$ue, max(gw$end[near])) + 1.5e5
    # files/c2only/zoom_xlim.tsv (peak, xmin_mb, xmax_mb; NA = automatic): x range trimmed by hand
    xf <- file.path(F, "zoom_xlim.tsv")
    if (file.exists(xf)) { xl <- read.delim(xf); k <- match(p$id, xl$peak)
      if (!is.na(k)) { if (!is.na(xl$xmin_mb[k])) lo2 <- xl$xmin_mb[k] * 1e6; if (!is.na(xl$xmax_mb[k])) hi2 <- xl$xmax_mb[k] * 1e6 } }
    xs2 <- scale_x_continuous(limits = c(lo2, hi2) / 1e6, expand = c(0, 0), labels = function(x) sprintf("%.1f", x))
    core2 <- geom_rect(data = data.frame(a = p$us / 1e6, b = p$ue / 1e6), aes(xmin = a, xmax = b), ymin = -Inf, ymax = Inf,
                       fill = col, alpha = 0.12, inherit.aes = FALSE)
    cc <- c2[c2$x >= lo2 & c2$x <= hi2, ]; tt <- t[t$pos >= lo2 & t$pos <= hi2, ]
    tr <- c("stat", "ls"); lsmax <- max(c(tt$ls, 0.5)) * 1.1
    d1 <- data.frame(x = cc$x / 1e6, y = cc$y, sig = cc$sig, track = factor("stat", tr))
    d2 <- data.frame(x = tt$pos / 1e6, y = tt$ls, tier = tt$tier, track = factor("ls", tr))
    band <- if (match(ch, unique(bp$CHROM)) %% 2) "#2F5F88" else "#6E96B8"
    q12 <- ggplot(d1, aes(x, y)) + core2 +
      geom_blank(data = data.frame(x = lo2 / 1e6, y = 0, track = factor(tr, tr))) +   # both tracks exist even if one is empty
      geom_point(data = d1[!d1$sig, ], colour = "grey35", size = 0.7, alpha = 0.8) +
      (if (any(d1$sig)) geom_point(data = d1[d1$sig, ], colour = "red", size = 1.1, alpha = 0.8)) +   # empty layers break ggh4x scales
      geom_line(data = d2, colour = band, linewidth = 0.35) + geom_point(data = d2, colour = band, size = 0.6) +
      (if (any(!is.na(d2$tier))) geom_point(data = d2[!is.na(d2$tier), ], aes(fill = tier), shape = 21, colour = "black", stroke = 0.25, size = 1.6)) +
      scale_fill_manual(values = tier_col, drop = FALSE) + xs2 +
      facet_grid(track ~ ., scales = "free_y", drop = FALSE) +
      ggh4x::facetted_pos_scales(y = list(track == "stat" ~ scale_y_continuous(expand = expansion(mult = c(0.02, 0.1)), n.breaks = 3),
        track == "ls" ~ scale_y_reverse(limits = c(lsmax, 0), expand = c(0, 0), n.breaks = 3, labels = function(b) ifelse(b == 0, "", b)))) +
      ggh4x::force_panelsizes(rows = c(1, 0.6)) +
      labs(title = sprintf("%s  (%s)", p$id, ch), x = NULL, y = NULL) + theme_bw(7) + noX +
      theme(panel.grid.minor = element_blank(), legend.position = "none", panel.spacing.y = unit(0, "mm"),
            strip.text = element_blank(), strip.background = element_blank(),
            plot.title = element_text(face = "bold", size = 7.5, margin = margin(0, 0, 1, 0),
                                      colour = if (p$lineage %in% c("zca_aus", "Australia")) "#5B2A93" else "#2E6B2A"),
            plot.margin = margin(2, 3, 0, 3))
    g3 <- gw[gw$end >= lo2 & gw$start <= hi2, ]
    # doublesex is split in two gene models (jg10020 + jg10022): drawn as one bar from the first start to the last end
    dm <- which(g3$id %in% ab$gene[ab$abbrev == "DSX"])
    if (length(dm) > 1) { g3$start[dm[1]] <- min(g3$start[dm]); g3$end[dm[1]] <- max(g3$end[dm]); g3 <- g3[-dm[-1], ] }
    g3$x0 <- pmax(g3$start, lo2) / 1e6; g3$x1 <- pmax(pmin(g3$end, hi2), pmax(g3$start, lo2) + 2e3) / 1e6
    g3$y <- -((seq_len(nrow(g3)) - 1) %% 2) * 0.5
    gl3 <- g3[g3$is_fam & g3$end >= p$us - ld & g3$start <= p$ue + ld, ]
    gl3$lab <- ifelse(gl3$id %in% ab$gene, ab$abbrev[match(gl3$id, ab$gene)], gl3$label)
    gl3$xm <- (gl3$x0 + gl3$x1) / 2
    # one label per name: tandem copies (JHAMT x2, JH esterase x3) become "name x n" at their mean position
    if (nrow(gl3)) { gl3 <- do.call(rbind, lapply(split(gl3, gl3$lab), function(d) { d1 <- d[1, ]; d1$xm <- mean(d$xm)
      if (nrow(d) > 1 && d1$lab != "DSX") d1$lab <- paste0(d1$lab, " ×", nrow(d)); d1 })) }
    q3 <- ggplot(g3) + core2 + geom_rect(aes(xmin = x0, xmax = x1, ymin = y - 0.18, ymax = y + 0.18),
                                         fill = ifelse(g3$is_fam & g3$id %in% gl3$id, fam_col, ifelse(!is.na(g3$full), "grey30", "grey75"))) +
      ggrepel::geom_text_repel(data = gl3, aes(xm, y - 0.2, label = lab), colour = fam_col, size = 2.1, fontface = "bold",
                               direction = "x", nudge_y = -0.75, segment.size = 0.2, segment.colour = "grey50",
                               min.segment.length = 0, box.padding = 0.15, seed = 1) +
      xs2 + scale_y_continuous(limits = c(-1.6, 0.3), breaks = NULL) + labs(x = NULL, y = NULL) + theme_bw(7) +
      theme(panel.grid = element_blank(), plot.margin = margin(0, 3, 4, 3))
    message(sprintf("  combined %s: %d SNPs, %d tags, %d genes, %d labels, lsmax %.2f, window %.3f-%.3f", p$id, nrow(d1), nrow(d2), nrow(g3), nrow(gl3), lsmax, lo2 / 1e6, hi2 / 1e6))
    if (nzchar(Sys.getenv("OT_ZOOM_DEBUG"))) { r1 <- try(ggplotGrob(q12)); r3 <- try(ggplotGrob(q3)); message("  q12 ok: ", !inherits(r1, "try-error"), "; q3 ok: ", !inherits(r3, "try-error")) }
    # rendered now: the plots refer to loop variables that later peaks overwrite
    zp[[p$id]] <- list(grob = patchwork::patchworkGrob(q12 / q3 + plot_layout(heights = c(1.6, 0.7))), lineage = p$lineage)
    keyt[[p$id]] <- data.frame(peak = p$id, gene = gl3$id, label = gl3$lab, full = gl3$full, family = gl3$fam)
    next
  }

  # --- combined figure, manhattan style (c2_panel.R hanging_blue): C2 in greys, local score hanging in blue, genes
  # inside the shaded interval as g1, g2, ... (names in the key table). Only the published (curated) peaks.
  if (p$id == p$peak) next
  first <- (match(p$id, cur$peak[cur$lineage == p$lineage] |> sort()) - 1) %% 3 == 0
  yl <- function(s) if (first) s else NULL
  # C2 and the hanging local score in one faceted plot (no gap, one 0 at the seam); left strips act as y titles
  tr <- c("C2", "Local\nscore")
  d1 <- data.frame(x = c2$x / 1e6, y = c2$y, track = factor(tr[1], tr))
  d2 <- data.frame(x = t$pos / 1e6, y = t$ls, track = factor(tr[2], tr), tier = t$tier)
  q12 <- ggplot(d1, aes(x, y)) + core + geom_point(colour = "grey18", size = 0.9) +
    geom_segment(data = d2, aes(xend = x, yend = 0), colour = "#6E96B8", linewidth = 0.3) +
    geom_point(data = d2[is.na(d2$tier), ], colour = "#2F5F88", size = 1.3) +
    geom_point(data = d2[!is.na(d2$tier), ], aes(fill = tier), shape = 21, colour = "black", stroke = 0.3, size = 2) +
    # peak id above the panel (as c2_freq_panel.R), in the colour of the lineage it was detected in
    labs(title = p$id) +
    scale_fill_manual(values = tier_col, drop = FALSE) + xs +
    facet_grid(track ~ ., scales = "free_y", switch = "y") +
    ggh4x::facetted_pos_scales(y = list(track == tr[1] ~ scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))),
      track == tr[2] ~ scale_y_reverse(limits = c(max(c(t$ls, 0.5)) * 1.08, 0), expand = expansion(mult = c(0.02, 0)),
                                       labels = function(b) ifelse(b == 0, "", b)))) +
    ggh4x::force_panelsizes(rows = c(1, 0.7)) + labs(x = NULL, y = NULL) + th + noX +
    theme(plot.title = element_text(face = "bold", size = 10, hjust = 0, margin = margin(0, 0, 2, 0),
                                    colour = if (p$lineage == "Australia") "#5B2A93" else "#2E6B2A"),
          panel.spacing.y = unit(0, "mm"), strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = if (first) element_text(angle = 90, size = 11) else element_blank(), plot.margin = margin(4, 4, 0, 4))
  # genes inside the shaded interval: only those with an informative annotation get a key (g1, g2, ... along the
  # chromosome) and a label; the rest are listed in the key table by gene id only
  gi <- gw[gw$inside, ]; gi$ann <- !is.na(gi$full); gi$key <- rep("", nrow(gi))   # a window may hold no gene (N6)
  gi$key[gi$ann] <- paste0("g", seq_len(sum(gi$ann)))
  gi$xm <- pmin(pmax((gi$start + gi$end) / 2, lo), hi) / 1e6
  # labels as in the manhattan: two alternating rows, spread along x with a minimum gap (push right, centred on their
  # genes, kept inside the window), each joined to its gene by an elbow
  gl <- gi[gi$ann, ]; gl <- gl[order(gl$xm), ]; w <- 0.06 * (hi - lo) / 1e6
  gl$lvl <- (seq_len(nrow(gl)) - 1) %% 2; gl$xl <- gl$xm
  for (h in 0:1) { o <- which(gl$lvl == h); if (!length(o)) next; v <- gl$xm[o]; n <- length(v)
    for (q in seq_len(n)[-1]) v[q] <- max(v[q], v[q - 1] + w)
    v <- v - (mean(v) - mean(gl$xm[o])); v <- v - min(0, v[1] - lo / 1e6 - w / 2) - max(0, v[n] - hi / 1e6 + w / 2)
    gl$xl[o] <- v }
  gl$yb <- -0.7 - 1.1 * gl$lvl; gl$yl <- gl$yb - 0.6
  mw <- 0.002 * (hi - lo)   # short genes drawn at a minimum visible width
  # bar ends computed here, not inside aes(): the plots render after the loop, when lo / hi belong to the last peak
  gw$trk <- "Genes"; if (nrow(gl)) gl$trk <- "Genes"
  gw$x0 <- (pmax(gw$start, lo) - mw) / 1e6; gw$x1 <- (pmin(gw$end, hi) + mw) / 1e6
  q3 <- ggplot(gw) + core + geom_rect(aes(xmin = x0, xmax = x1, ymin = -0.25, ymax = 0.25),
                                      fill = ifelse(gw$inside & !is.na(gw$full), "grey20", "grey70")) +
    geom_segment(data = gl, aes(x = xm, xend = xm, y = -0.3, yend = yb), colour = "grey60", linewidth = 0.2) +
    geom_segment(data = gl, aes(x = xm, xend = xl, y = yb, yend = yl + 0.3), colour = "grey60", linewidth = 0.2) +
    geom_text(data = gl, aes(xl, yl, label = key), size = 2.3, fontface = ifelse(gl$is_fam, "bold", "plain"),
              colour = ifelse(gl$is_fam, fam_col, "black")) +
    # "Genes" as a left strip like C2 / Local score, with an invisible two-digit axis label so it sits at the same distance
    facet_grid(trk ~ ., switch = "y") +
    xs + scale_y_continuous(limits = c(-3, 0.5), breaks = 0, labels = "00") + labs(x = NULL, y = NULL) + th +
    theme(plot.margin = margin(2, 4, 8, 4), axis.text.y = element_text(colour = "transparent"), axis.ticks.y = element_blank(),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = if (first) element_text(angle = 90, size = 11) else element_blank())
  zp[[p$id]] <- list(q12, q3, lineage = p$lineage)
  if (nrow(gi)) keyt[[p$id]] <- data.frame(key = ifelse(gi$ann, paste0(p$id, "_", gi$key), ""), lineage = p$lineage, chr = ch,
    peak = p$id, start = gi$start, end = gi$end, gene_id = gi$id, name = ifelse(gi$ann, gi$full, "no informative annotation"),
    literature_pick = gi$pick, lit_family = gi$fam)
}

if (comb) {   # Figure S9 (v2.6b): literature-gene peaks, four columns, Australian rows first, then North American rows
  ids <- names(zp); ids <- ids[order(substr(ids, 1, 1) != "A", as.integer(gsub("\\D", "", ids)))]
  nc <- 4; rows <- unlist(lapply(split(ids, substr(ids, 1, 1) != "A"), function(v) split(v, ceiling(seq_along(v) / nc))), recursive = FALSE)
  message("combined panels: ", paste(ids, collapse = ", "))
  pl <- unlist(lapply(rows, function(r) { r <- c(r, rep(NA, nc - length(r)))
    lapply(r, function(id) if (is.na(id)) plot_spacer() else wrap_elements(full = zp[[id]]$grob)) }),
    recursive = FALSE)
  G <- wrap_plots(pl, ncol = nc) + plot_annotation(caption = "Position (Mb)", theme = theme(plot.caption = element_text(hjust = 0.5, size = 8)))
  for (e in c("png", "svg")) ggsave(file.path(od, paste0("zooms_literature.", e)), G, width = 18, height = 5.2 * length(rows) + 0.6,
                                    units = "cm", dpi = 400, bg = "white", device = if (e == "svg") svglite::svglite else NULL)
  write.table(do.call(rbind, keyt), file.path(od, "zooms_literature_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
  message("c2_zooms.R completed successfully (combined: ", paste(ids, collapse = ", "), ")"); quit(save = "no")
}
if (length(ext)) { message("c2_zooms.R completed successfully (variant ", run, ": ", nrow(pk), " zooms)"); quit(save = "no") }
# 9-panel figure: Australia in two rows of three, North America in one; each panel = C2 / local score / genes
ids <- c(sort(cur$peak[cur$lineage == "Australia"]), sort(cur$peak[cur$lineage == "North America"]))
ids <- ids[ids %in% names(zp)]
rows <- split(ids, ceiling(seq_along(ids) / 3))
pl <- unlist(lapply(rows, function(r) { r <- c(r, rep(NA, 3 - length(r)))
  unlist(lapply(1:2, function(k) lapply(r, function(id) if (is.na(id)) plot_spacer() else zp[[id]][[k]])), recursive = FALSE) }), recursive = FALSE)
# one shared x-axis title under the whole grid (each panel has its own chromosome and window)
xt <- grid::textGrob("Chromosome position (Mb)", gp = grid::gpar(fontsize = 12))
G <- wrap_elements(full = wrap_plots(pl, ncol = 3, heights = rep(c(1.7, 0.55), length(rows)))) /
  wrap_elements(full = xt) + plot_layout(heights = c(3.7 * length(rows), 0.3))
ggsave(out_dir("c2only_zooms_panel.png"), G, width = 10.2, height = 3.7 * length(rows) + 0.3, dpi = 300, bg = "white")
kt <- do.call(rbind, keyt); kt <- kt[order(match(kt$lineage, names(lin)), match(kt$chr, unique(bp$CHROM)), kt$start), ]
write.table(kt, out_dir("c2only_zooms_gene_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
message("c2_zooms.R completed successfully")
