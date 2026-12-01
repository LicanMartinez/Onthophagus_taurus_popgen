# c2_panel.R  Static and interactive figures of the C2-only candidate set (c2_peaks.R).
# Per lineage: C2 per SNP against the ABC source (red = above POD 99.9 %) and the RAD-tag local score (Lindley,
# xi = 1) with the per-chromosome null thresholds: 99 % dashed black, 95 % dotted orange. Triangles = peaks, coloured by set:
# canonical (local score 99 %), suggestive (local score 95 %), stack only (>= 3 SNPs above POD, D13 rule).
# Labels = peak id + literature families of its genes (annotation after detection).
# The HTML: hover a triangle for the literature-supported genes, click for every gene of the core, keep / drop
# remembered in the browser.
# Inputs:  baypass/pop_contrasts/files/baypass_snps.tsv.gz ; baypass/pop_contrasts/files/c2only/{c2_peaks,c2_candidate_genes,
#          c2_localscore_null}.tsv, c2_tags.tsv.gz ; ../candidates_curation/files/literature_gene_list.tsv
# Outputs: baypass/<set>/c2only_manhattan.png, c2only_localscore_{stacked,mirrored}.png ; baypass/<set>/c2only_peaks_interactive.html (plotly.js from cdnjs)
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_panel.R

suppressPackageStartupMessages({ library(ggplot2); library(jsonlite) })
# OT_C2_RUN=<variant> draws a robustness run (<set>/files/c2only/robustness/<variant>/), with OT_C2_SET
# (default demes9) for its BayPass set; outputs go to <set>/ and carry the suffix _<variant> unless it is the set name.
S <- "05_selection/scans/baypass"; set <- Sys.getenv("OT_C2_SET", "demes9"); run <- Sys.getenv("OT_C2_RUN", "")
if (run == set) run <- ""; sfx <- if (nzchar(run)) paste0("_", run) else ""
key_sfx <- paste0(if (set != "demes9") paste0("_", set) else "", sfx)   # browser keep/drop store, one per figure
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
OUT <- Sys.getenv("OT_C2_OUT", ""); out_dir <- function(...) if (nzchar(OUT)) file.path(OUT, ...) else bp_dir(set, ...)   # OT_C2_OUT: output root (pop_branches)
F <- if (nzchar(OUT)) out_dir("files/c2only") else bp_dir(set, "files/c2only", if (nzchar(run)) file.path("robustness", run) else ""); set.seed(1)
bp <- read.delim(gzfile(bp_dir(set, "files/baypass_snps.tsv.gz")), colClasses = c(CHROM = "character"))
bp <- bp[!(bp$comp == "chr5" & bp$omega == "chr5"), ]
pk <- read.delim(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character")); pk <- pk[!is.na(pk$peak), ]
gn <- read.delim(file.path(F, "c2_candidate_genes.tsv"), colClasses = c(chr = "character"), stringsAsFactors = FALSE)
tg <- read.delim(gzfile(file.path(F, "c2_tags.tsv.gz")), colClasses = c(chr = "character"))
nl <- read.delim(file.path(F, "c2_localscore_null.tsv"), colClasses = c(chr = "character"))
lit <- read.delim("05_selection/candidates_curation/files/literature_gene_list.tsv", stringsAsFactors = FALSE)
chroms <- unique(bp$CHROM)
lin <- list(Australia = list(c2 = "aus_vs_italy", lab = "C2 Australia vs Italy"),
            `North America` = list(c2 = "usa_vs_aus", lab = "C2 USA vs Australia"))
# extra contrasts (OT_C2_EXTRA, as in c2_peaks.R; OT_C2_BP = their table): one more lineage block each, named by its
# contrast, with labels from OT_C2_EXTRA_LAB (comma-separated, same order)
ext <- strsplit(Sys.getenv("OT_C2_EXTRA", ""), ",")[[1]]; ext_lab <- strsplit(Sys.getenv("OT_C2_EXTRA_LAB", ""), ",")[[1]]
for (i in seq_along(ext)) lin[[ext[i]]] <- list(c2 = ext[i], lab = if (length(ext_lab) >= i) ext_lab[i] else ext[i])
if (length(ext)) { bp <- read.delim(gzfile(Sys.getenv("OT_C2_BP")), colClasses = c(CHROM = "character")); bp <- bp[!(bp$comp == "chr5" & bp$omega == "chr5"), ] }
# OT_C2_ONLY_EXTRA=1: drop the two canonical C2 lineages and draw the extra statistics alone (files get the suffix _only);
# OT_C2_STAT names the statistic in the track strips (default C2)
only_ext <- length(ext) && Sys.getenv("OT_C2_ONLY_EXTRA", "") == "1"
if (only_ext) { lin <- lin[ext]; sfx <- paste0(sfx, "_only") }
stat_lab <- Sys.getenv("OT_C2_STAT", "C2")
trk_lab <- function(x) { x <- sub("^C2 per SNP$", paste0(stat_lab, "\n(per SNP)"), x); sub("^C2 local score", paste(stat_lab, "local score"), x) }
nlin <- length(lin)
lin_lab <- setNames(sapply(names(lin), function(L) if (L %in% ext) sub("^C2 ", "", lin[[L]]$lab) else L), names(lin))
set_col <- c(`canonical (local score 99 %)` = "#C00000", `suggestive (local score 95 %)` = "#E07000", `stack only` = "#7F7F7F")

len <- tapply(bp$POS, bp$CHROM, max)[chroms]
off <- c(0, cumsum(len[-length(len)] + 2e6)); names(off) <- chroms
gx <- function(chr, x) (off[chr] + x) / 1e6
short <- sub(" \\(.*| /.*", "", lit$family); names(short) <- lit$family
fam_lab <- function(p) { f <- unique(unlist(strsplit(gn$lit_family[gn$peak == p & gn$lit_family != ""], "; ")))
  f <- f[f %in% names(short)]   # pieces of a family name split at "; " are not families
  if (length(f)) paste0("\n", paste(short[f], collapse = "; ")) else "" }
pk$x <- gx(pk$chr, (pk$start + pk$end) / 2); pk$label <- paste0(pk$peak, sapply(pk$peak, fam_lab))

# --- static ----------------------------------------------------------------------------------------------------
# Support tiers of the local score: 99 % (canonical) red, 95 % (suggestive) orange, 90 % yellow. The 90 % tier is drawn
# here only (excursions between the 90 % and 95 % null quantiles, no peak id or gene list in c2_peaks.tsv); stack-only
# peaks are not drawn. Every SNP is plotted (no thinning, which made C2 look discontinuous at the old cut-off of 5).
tier_col <- c(`99 %` = "#C00000", `95 %` = "#E07000", `90 %` = "#E8B800")
pk_s <- pk[pk$set != "stack only", ]
pk_s$tier <- ifelse(pk_s$set == "canonical (local score 99 %)", "99 %", "95 %")
p90 <- do.call(rbind, lapply(split(tg, list(tg$lineage, tg$chr), drop = TRUE), function(t) {
  t <- t[order(t$pos), ]; ex <- cumsum(c(1, head(t$ls, -1) == 0)); n <- nl[nl$chr == t$chr[1], ]
  do.call(rbind, lapply(unique(ex), function(e) { m <- which(ex == e)[which.max(t$ls[ex == e])]
    if (t$ls[m] > n$thr90 && t$ls[m] <= n$thr95) data.frame(lineage = t$lineage[1], chr = t$chr[1], pos = t$pos[m], x = gx(t$chr[1], t$pos[m]), local_score = t$ls[m]) })) }))
# 90 % excursions get an id (CAy01, CNy01, ...) and the literature families of the genes within the same +-100 kb
# core as the peaks (c2_peaks.R); written to c2_p90_excursions.tsv for c2_zooms.R
if (!is.null(p90)) {
  genes <- read.delim("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
  bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
  te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
  p90$chr <- as.character(p90$chr); p90 <- p90[order(p90$lineage, match(p90$chr, chroms), p90$pos), ]
  p90$peak <- ave(p90$pos, p90$lineage, FUN = seq_along); p90$peak <- sprintf("%sy%02d", ifelse(p90$lineage == "Australia", "CA", ifelse(p90$lineage == "North America", "CN",
                                    paste0("CX", match(p90$lineage, ext), "_"))), p90$peak)
  p90$core_start <- pmax(0, p90$pos - 1e5); p90$core_end <- p90$pos + 1e5
  p90$lit_family <- sapply(seq_len(nrow(p90)), function(i) { g <- genes[genes$chr == p90$chr[i] & genes$end >= p90$core_start[i] & genes$start <= p90$core_end[i], ]
    d <- paste(bh$OT2_description[match(g$id, bh$id)], bh$ecdy_description[match(g$id, bh$id)]); d <- d[!grepl(te, d)]
    paste(lit$family[sapply(lit$match_regex, function(r) any(grepl(r, d, ignore.case = TRUE, perl = TRUE)))], collapse = "; ") })
  p90$label <- paste0(p90$peak, sapply(p90$lit_family, function(f) if (nzchar(f)) paste0("\n", paste(short[strsplit(f, "; ")[[1]]], collapse = "; ")) else ""))
  write.table(p90[, c("lineage", "peak", "chr", "pos", "core_start", "core_end", "local_score", "lit_family")], file.path(F, "c2_p90_excursions.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
} else p90 <- NULL
# OT_C2_NO90=1: only the 95 and 99 % tiers are drawn (no 90 % triangles or yellow points)
no90 <- Sys.getenv("OT_C2_NO90", "") == "1"; if (no90) { p90 <- NULL; tier_col <- tier_col[c("99 %", "95 %")] }
# Hand curation (c2_peak_curation.tsv, from Lican's review of the zooms): the published id (A03, A10a, U07a: lineage +
# chromosome, a/b when a chromosome has two) and the literature-picked genes replace the automatic id and families
cf <- file.path(F, "c2_peak_curation.tsv")
if (file.exists(cf)) {
  cur <- read.delim(cf, colClasses = c(chr = "character"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  relab <- function(d) { i <- match(d$peak, cur$auto_id); k <- !is.na(i)
    cl <- cur$cherry_labels[i[k]]; d$label[k] <- ifelse(is.na(cl) | cl == "", cur$peak[i[k]], paste0(cur$peak[i[k]], "\n", cl)); d$peak[k] <- cur$peak[i[k]]; d }   # peak id alone when no gene fits a literature family
  pk_s <- relab(pk_s); if (!is.null(p90)) p90 <- relab(p90)
  if (Sys.getenv("OT_C2_ID_ONLY", "") == "1") { pk_s$label <- pk_s$peak; if (!is.null(p90)) p90$label <- p90$peak }   # ids only; genes go to a table
}
tri_all <- rbind(data.frame(lineage = pk_s$lineage, x = pk_s$x, local_score = pk_s$local_score, label = pk_s$label, tier = pk_s$tier),
                 if (!is.null(p90)) data.frame(lineage = p90$lineage, x = p90$x, local_score = p90$local_score, label = p90$label, tier = "90 %"))
tri_all$tier <- factor(tri_all$tier, levels = names(tier_col))
# the labels exactly as drawn, for c2_label_editor.R (so hand placement sees the real label sizes)
lt <- tri_all[tri_all$lineage %in% names(lin), ]
write.table(data.frame(lineage = lt$lineage, peak = sub("\n.*", "", lt$label), x = round(lt$x, 3), tier = sub(" %", "", lt$tier),
                       label = gsub("\n", "\\\\n", lt$label)), file.path(F, paste0("c2_label_table", sfx, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")

c2 <- do.call(rbind, lapply(names(lin), function(L) { s <- lin[[L]]
  d <- data.frame(lineage = L, track = "C2 per SNP", chr = bp$CHROM, x = gx(bp$CHROM, bp$POS), y = bp[[paste0("C2_", s$c2)]])
  d[!is.na(d$y), ] }))
ls <- data.frame(lineage = tg$lineage, track = "C2 local score\n(per RAD tag)", chr = tg$chr, x = gx(tg$chr, tg$pos), y = tg$ls)
pts <- rbind(c2, ls); pts$band <- factor(match(pts$chr, chroms) %% 2)
pts$track <- factor(pts$track, levels = c("C2 per SNP", "C2 local score\n(per RAD tag)"))
thr <- merge(data.frame(lineage = rep(names(lin), each = length(chroms)), chr = chroms), nl)
thr$x0 <- gx(thr$chr, 0); thr$x1 <- gx(thr$chr, len[thr$chr]); thr$track <- factor("C2 local score\n(per RAD tag)", levels = levels(pts$track))
# local-score tier of each RAD tag against its chromosome's null quantiles: filled circles (pch 21, black border)
# in yellow / orange / red instead of threshold lines
tier_of <- function(chr, y) { n <- nl[match(chr, nl$chr), ]
  factor(ifelse(y > n$thr99, "99 %", ifelse(y > n$thr95, "95 %", ifelse(y > n$thr90 & !no90, "90 %", NA))), levels = names(tier_col)) }
pts$tier <- factor(NA, levels = names(tier_col)); k <- pts$track == "C2 local score\n(per RAD tag)"; pts$tier[k] <- tier_of(pts$chr[k], pts$y[k])
ymax <- aggregate(y ~ lineage + track, pts, max)
ytop <- setNames(ymax$y[ymax$track == "C2 per SNP"], ymax$lineage[ymax$track == "C2 per SNP"])
tri <- tri_all; tri$track <- factor("C2 per SNP", levels = levels(pts$track)); tri$y <- ytop[tri$lineage] * 1.2
# drop lines from each triangle down to zero, through both tracks of its lineage, drawn behind the points
drop <- rbind(data.frame(tri[, c("lineage", "x", "tier")], track = "C2 per SNP", y = tri$y),
              data.frame(tri[, c("lineage", "x", "tier")], track = "C2 local score\n(per RAD tag)",
                         y = tri$local_score))   # local-score track: from the peak's maximum down to zero
drop$track <- factor(drop$track, levels = levels(pts$track))
bands <- scale_colour_manual(values = c(`0` = "grey55", `1` = "grey30"))
# Peak labels laid out by hand (ggrepel scattered them): per lineage, sorted along the genome and spread with a minimum
# gap, each joined to its triangle by an elbow (up from the triangle, then across). t needs lineage, x, y (triangle,
# signed: labels go away from zero), label, tier; unit = label offset scale per row (same length as nrow(t)).
xmax <- max(gx(chroms, len))
hf <- file.path(F, "c2_label_positions.tsv"); hand <- if (file.exists(hf)) read.delim(hf) else NULL
# OT_C2_LAB_ABOVE=1: each label straight above its triangle, no connector; overlaps are fixed by hand in
# c2_label_nudge.tsv (peak, hjust, dx_mb: horizontal justification and shift in genome Mb)
lab_above <- Sys.getenv("OT_C2_LAB_ABOVE", "") == "1"
nf <- file.path(F, "c2_label_nudge.tsv"); nudge <- if (file.exists(nf)) read.delim(nf, stringsAsFactors = FALSE) else NULL
lab_geoms <- function(t, unit, panel_in = 7.6, use_hand = FALSE) {
  k <- t$label != ""; t <- t[k, ]; unit <- unit[k]; t$xl <- t$x
  if (lab_above) { m <- match(sub("\n.*", "", t$label), nudge$peak)
    t$hj <- ifelse(is.na(m), 0.5, nudge$hjust[m]); t$xl <- t$x + ifelse(is.na(m), 0, nudge$dx_mb[m])
    t$s <- ifelse(t$y < 0, -1, 1); t$unit <- unit
    return(list(geom_text(data = t, aes(xl, y + s * 0.05 * unit, label = label, colour = tier, hjust = hj, vjust = ifelse(s > 0, 0, 1)),
                          size = 3, lineheight = 0.9))) }
  # label width in genome units from its longest line (size 3 text ~ 0.068 in per character)
  w <- sapply(strsplit(t$label, "\n"), function(l) max(nchar(l))) * 0.078 * xmax / panel_in
  pad <- 0.12 * xmax / panel_in
  # two heights, alternating along the genome; labels only need to clear their neighbours on the same height
  t$lvl <- 0
  for (L in unique(t$lineage)) { i <- which(t$lineage == L); i <- i[order(t$x[i])]; t$lvl[i] <- (seq_along(i) - 1) %% 2
    for (h in 0:1) { o <- i[t$lvl[i] == h]; if (!length(o)) next; v <- t$x[o]; ww <- w[o]; n <- length(v)
      v <- pmin(pmax(v, ww / 2), xmax - ww / 2)                     # keep each label inside the panel
      for (q in seq_len(n)[-1]) v[q] <- max(v[q], v[q - 1] + (ww[q] + ww[q - 1]) / 2 + pad)   # push right only as needed
      v[n] <- min(v[n], xmax - ww[n] / 2)
      if (n > 1) for (q in (n - 1):1) v[q] <- min(v[q], v[q + 1] - (ww[q] + ww[q + 1]) / 2 - pad)   # then back from the edge
      t$xl[o] <- v } }
  s <- ifelse(t$y < 0, -1, 1); t$y1 <- t$y + s * (0.10 + 0.30 * t$lvl) * unit; t$y2 <- t$y + s * (0.22 + 0.30 * t$lvl) * unit
  # hand placement from c2_label_editor.html (c2_label_positions.tsv), manhattan only: label x and height (y_rel x C2 max)
  if (use_hand && !is.null(hand)) { m <- match(paste(t$lineage, sub("\n.*", "", t$label)), paste(hand$lineage, hand$peak)); k <- !is.na(m)
    # the editor stores the first line's baseline; the label's bottom (vjust 0 here) sits ~0.1 x C2 max lower;
    # the line runs straight from the triangle to the label, as in the editor
    t$xl[k] <- hand$x_mb[m[k]]; t$y2[k] <- (hand$y_rel[m[k]] - 0.1) * unit[k]; t$y1[k] <- t$y[k] + 0.03 * unit[k] }
  # the line ends under the label, or at its side when the triangle lies beyond the label's width (hand placement)
  t$xe <- t$xl; t$ye <- t$y2
  if (use_hand && !is.null(hand)) { two <- grepl("\n", t$label); mid <- t$y2 + s * ifelse(two, 0.075, 0.035) * unit
    # one-line labels (peak id only) keep the line ending under the label centre: the estimated width is too coarse for
    # a short id and the side end missed the text (N3, Lican 2026-10-24)
    lft <- k & two & t$x < t$xl - w / 2; rgt <- k & two & t$x > t$xl + w / 2
    t$xe[lft] <- t$xl[lft] - w[lft] / 2 - pad / 3; t$xe[rgt] <- t$xl[rgt] + w[rgt] / 2 + pad / 3; t$ye[lft | rgt] <- mid[lft | rgt] }
  t$vj <- ifelse(s > 0, 0, 1); t$s <- s; t$unit <- unit   # as columns, so the 2nd-line layer (subset of rows) stays aligned
  list(geom_segment(data = t, aes(x = x, xend = x, y = y + s * 0.03 * unit, yend = y1, colour = tier), linewidth = 0.3),
       geom_segment(data = t, aes(x = x, xend = xe, y = y1, yend = ye, colour = tier), linewidth = 0.3),
       # peak id upright, gene names in italics (two text layers: line 1 = id, line 2 = genes)
       geom_text(data = t, aes(xl, y2 + s * 0.02 * unit, label = sub("\n.*", "", label), colour = tier,
                               vjust = ifelse(s > 0, ifelse(grepl("\n", label), -1.3, 0), 1)), size = 3),
       if (any(grepl("\n", t$label))) geom_text(data = t[grepl("\n", t$label), ], aes(xl, y2 + s * 0.02 * unit, label = sub("^[^\n]*\n", "", label), colour = tier,
                               vjust = ifelse(y < 0, 2.3, 0)), size = 3, fontface = "italic"))
}
xs <- scale_x_continuous(breaks = gx(chroms, len / 2), labels = chroms, expand = c(0.01, 0))
th <- theme_bw(11) + theme(legend.position = "bottom", panel.grid = element_blank(), strip.placement = "outside",
                          strip.background = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
tiers <- list(scale_fill_manual(values = tier_col, name = "local-score support", drop = FALSE, na.translate = FALSE),
              scale_colour_manual(values = tier_col, guide = "none"))
# non-canonical figures (canonical = the hanging manhattans) go to other_plots/, or to OT_C2_ACC; with OT_C2_ACC the
# hanging manhattans of a non-only run (extra statistics next to the C2 tracks, for comparison) go there too
acc <- Sys.getenv("OT_C2_ACC", "other_plots"); hang_acc <- nzchar(Sys.getenv("OT_C2_ACC", "")) && !only_ext
dir.create(out_dir(acc), showWarnings = FALSE)
# OT_LS_LINE=1: the local score drawn as a line along each chromosome (support tiers still as filled points)
ls_line <- Sys.getenv("OT_LS_LINE", "") == "1"
for (nm in c("pts", "drop", "tri")) { d <- get(nm); d <- d[d$lineage %in% names(lin), ]; d$lineage <- factor(d$lineage, levels = names(lin)); assign(nm, d) }   # panel order = lin
hi_pts <- pts[!is.na(pts$tier), ]; hi_pts <- hi_pts[order(hi_pts$tier), ]
# hang = TRUE: the variant with each lineage's local-score track upside down, hanging from its C2 track
# variant "hanging_blue": the same, with the hanging local-score track in blue-greys so it reads as another statistic
for (v in c("", "_hanging", "_hanging_blue")) {
hang <- nzchar(v); blue <- v == "_hanging_blue"
ls_scale <- if (hang) scale_y_reverse(expand = expansion(mult = c(0.05, 0)), labels = function(b) ifelse(b == 0, "", b))   # one 0 at the seam
            else scale_y_continuous(expand = expansion(mult = c(0.02, 0.05)))
pb <- pts[is.na(pts$tier), ]; if (blue) pb$band <- factor(ifelse(pb$track == "C2 per SNP", as.character(pb$band), paste0("b", pb$band)))
lsl <- pts[pts$track != "C2 per SNP", ]; lsl <- lsl[order(lsl$lineage, lsl$x), ]
if (blue) lsl$band <- factor(paste0("b", lsl$band))
if (ls_line) pb <- pb[pb$track == "C2 per SNP", ]
bands_v <- scale_colour_manual(values = c(`0` = "grey42", `1` = "grey18", b0 = "#6E96B8", b1 = "#2F5F88"))
g <- ggplot(pts, aes(x, y)) +
  geom_segment(data = drop, aes(x = x, xend = x, y = 0, yend = y, colour = tier), linewidth = 0.35, alpha = 0.6) + tiers +
  ggnewscale::new_scale_colour() +
  geom_point(data = pb, aes(colour = band), size = 0.9, show.legend = FALSE) +
  (if (ls_line) geom_line(data = lsl, aes(group = interaction(lineage, chr), colour = band), linewidth = 0.3, show.legend = FALSE)) +
  # one small point per RAD tag on the local-score line (the 95 / 99 % tags are drawn filled on top)
  (if (ls_line) geom_point(data = lsl[is.na(lsl$tier), ], aes(colour = band), size = 0.45, show.legend = FALSE)) + bands_v +
  geom_point(data = hi_pts, aes(fill = tier), shape = 21, colour = "black", stroke = 0.25, size = 1.8) +
  ggnewscale::new_scale_colour() +
  geom_point(data = tri, aes(x, y, fill = tier), shape = 25, size = 3.4, colour = "black", stroke = 0.2) +
  lab_geoms(tri, ytop[as.character(tri$lineage)], use_hand = TRUE) +
  tiers + guides(fill = guide_legend(override.aes = list(shape = 25))) +
  # nested strips: one lineage strip spanning its two tracks (larger text, lineage colour), then the track strips
  ggh4x::facet_nested(lineage + track ~ ., scales = "free_y", switch = "y",
                      labeller = labeller(track = trk_lab, lineage = as_labeller(lin_lab)),
                      strip = ggh4x::strip_nested(by_layer_y = FALSE,
                        background_y = ggh4x::elem_list_rect(fill = c(c("#DCD0F0", "#CFE8C8", rep("#F2E3C6", nlin))[seq_len(nlin)], rep(NA, 2 * nlin)),
                                                             colour = c(rep("grey40", nlin), rep(NA, 2 * nlin))),
                        text_y = ggh4x::elem_list_text(size = c(rep(if (nlin > 2) 10 else 12.5, nlin), rep(10, 2 * nlin)),
                                                       face = c(rep("bold", nlin), rep("plain", 2 * nlin))))) + xs +
  ggh4x::facetted_pos_scales(y = list(track == "C2 per SNP" ~ scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))),
                                      track != "C2 per SNP" ~ ls_scale)) +
  labs(x = NULL, y = NULL) + th + theme(strip.text.y.left = element_text(angle = 90))
if (hang) g <- g + ggh4x::force_panelsizes(rows = rep(c(1, 0.7), nlin)) +
  theme(panel.spacing.y = unit(head(rep(c(0, 4), nlin), -1), "mm"))
ggsave(out_dir(if (hang && !hang_acc) "" else acc, paste0("c2only_manhattan", v, sfx, ".png")), g, width = 10.2, height = 7.5 * max(1, nlin / 2 * 0.8), dpi = 300, bg = "white", limitsize = FALSE)
# vector copy of the manuscript variant (Figure 5)
if (blue) ggsave(out_dir(if (hang && !hang_acc) "" else acc, paste0("c2only_manhattan", v, sfx, ".svg")), g, width = 10.2,
                 height = 7.5 * max(1, nlin / 2 * 0.8), bg = "white", limitsize = FALSE, device = svglite::svglite)
}

# Local score only, no threshold lines: one track per lineage, stacked or mirrored (Australia up, North America down).
for (mirror in c(FALSE, TRUE)) {
  sg <- function(L) if (mirror) ifelse(L == "North America", -1, 1) else 1
  d <- ls; d$tier <- tier_of(d$chr, d$y); d$y <- d$y * sg(d$lineage); d$band <- factor(match(d$chr, chroms) %% 2)
  t <- tri_all; off_t <- 0.15 * max(ls$y); t$y <- (t$local_score + off_t) * sg(t$lineage)
  t$shape <- ifelse(t$y < 0, 24, 25); t$ylab <- t$y + sign(t$y) * off_t
  dh <- d[!is.na(d$tier), ]; dh <- dh[order(dh$tier), ]
  g <- ggplot(d, aes(x, y)) +
    geom_segment(data = t, aes(x = x, xend = x, y = 0, yend = y, colour = tier), linewidth = 0.35, alpha = 0.6) + tiers +
    ggnewscale::new_scale_colour() +
    (if (ls_line) geom_line(data = d[order(d$lineage, d$x), ], aes(group = interaction(lineage, chr), colour = band), linewidth = 0.3, show.legend = FALSE)
     else geom_point(data = d[is.na(d$tier), ], aes(colour = band), size = 0.9, show.legend = FALSE)) + bands +
    geom_point(data = dh, aes(fill = tier), shape = 21, colour = "black", stroke = 0.25, size = 1.8) +
    ggnewscale::new_scale_colour() +
    geom_point(data = t, aes(x, y, fill = tier, shape = I(shape)), size = 3.4, colour = "black", stroke = 0.2) +
    lab_geoms(t, rep(max(ls$y), nrow(t))) +
    tiers + guides(fill = guide_legend(override.aes = list(shape = 25))) + xs + labs(x = NULL, y = "C2 local score (per RAD tag)") + th
  g <- if (mirror) g + geom_hline(yintercept = 0, linewidth = 0.3) +
         scale_y_continuous(labels = abs, expand = expansion(mult = 0.15)) +
         annotate("text", x = -Inf, y = c(Inf, -Inf), label = c("Australia vs Italy", "USA vs Australia"),
                  hjust = -0.05, vjust = c(1.5, -0.5), size = 4, fontface = "bold")
       else g + facet_grid(lineage ~ ., switch = "y") + scale_y_continuous(expand = expansion(mult = c(0.02, 0.3)))
  ggsave(out_dir(acc, paste0("c2only_localscore_", if (mirror) "mirrored" else "stacked", sfx, ".png")), g,
         width = 8.5, height = if (mirror) 5.5 else 5, dpi = 300, bg = "white")
}

# --- interactive -----------------------------------------------------------------------------------------------
dat <- lapply(names(lin), function(L) { s <- lin[[L]]
  d <- c2[c2$lineage == L, ]   # every SNP, as in the static figure
  t <- tg[tg$lineage == L, ]; p <- pk_s[pk_s$lineage == L, ]; q <- p90[p90$lineage == L, ]
  peaks <- c(lapply(seq_len(nrow(p)), function(i) {
    g <- gn[gn$peak == p$peak[i], ]; g <- g[order(g$lit_family == "", g$dist_peak_kb), ]
    m <- match(sub("; .*", "", g$lit_family), lit$family)
    list(id = p$peak[i], set = p$tier[i], x = round(p$x[i], 3), lo = round(gx(p$chr[i], p$core_start[i]), 3), hi = round(gx(p$chr[i], p$core_end[i]), 3),
         span = sprintf("%s:%.2f-%.2f Mb", p$chr[i], p$start[i] / 1e6, p$end[i] / 1e6), n_pod = p$n_snps_pod[i], c2_max = p$c2_max[i],
         ls = p$local_score[i], p_chr = p$p_chr[i], d13 = p$d13[i],
         genes = lapply(seq_len(nrow(g)), function(k) list(gene = sub("\\.t1$", "", g$gene[k]),
           desc = ifelse(is.na(g$OT2_description[k]), g$ecdy_description[k], g$OT2_description[k]), lit = g$lit_family[k] != "",
           te = g$te_like[k] %in% c(TRUE, "TRUE"), fam = g$lit_family[k], trait = lit$trait[m[k]], src = lit$source[m[k]], dist = g$dist_peak_kb[k])))
  }), lapply(seq_len(NROW(q)), function(i)   # 90 % tier: drawn only, no peak id or gene list
    list(id = sprintf("90%% #%d", i), set = "90 %", x = round(q$x[i], 3), lo = round(q$x[i] - 0.15, 3), hi = round(q$x[i] + 0.15, 3),
         span = sprintf("%.2f Mb (genome axis)", q$x[i]), n_pod = NA, c2_max = NA, ls = q$local_score[i], p_chr = NA, d13 = "", genes = list())))
  list(name = L, c2lab = s$lab, c2 = list(x = round(d$x, 3), y = round(d$y, 2), band = match(d$chr, chroms) %% 2),
       ls = list(x = round(gx(t$chr, t$pos), 3), y = round(t$ls, 2), band = match(t$chr, chroms) %% 2), peaks = peaks)
})
chrs <- lapply(chroms, function(ch) list(chr = ch, lo = off[[ch]] / 1e6, hi = (off[[ch]] + len[[ch]]) / 1e6))
json <- toJSON(list(lineages = dat, chrs = chrs, set_col = as.list(tier_col)), auto_unbox = TRUE, na = "null", digits = NA)

html <- paste0('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>C2-only peaks review', key_sfx, '</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/plotly.js/2.27.0/plotly.min.js"></script>
<style>
body{font-family:Arial,sans-serif;margin:0;background:#fff;color:#222}
header{padding:8px 16px;border-bottom:1px solid #ddd;display:flex;gap:16px;align-items:center;flex-wrap:wrap}
main{display:flex;gap:0}#plots{flex:1;min-width:0}#side{width:380px;border-left:1px solid #ddd;padding:10px 14px;height:calc(100vh - 50px);overflow:auto;font-size:13px}
.leg span{display:inline-block;width:10px;height:10px;margin:0 4px 0 10px;vertical-align:middle}
.g{padding:3px 0;border-bottom:1px dotted #ddd}.lit{font-weight:bold}.te{color:#999}.fam{color:#555;font-size:12px}
textarea{width:100%;height:90px;font-size:11px}button{margin:4px 4px 4px 0}
</style></head><body>
<header><b>C2-only peaks: hover a triangle for literature candidates, click for all genes</b>
<select id="lin"></select><span class="leg">local-score support:<span style="background:#C00000"></span>99 %<span style="background:#E07000"></span>95 %<span style="background:#E8B800"></span>90 % (no gene list)</span></header>
<main><div id="plots"><div id="p" style="height:calc(100vh - 60px)"></div></div>
<div id="side"><p>Click a triangle.</p></div></main>
<script>
const D=', json, ';
const KEY="ot_c2only_peak_decisions', key_sfx, '";let dec={};try{dec=JSON.parse(localStorage.getItem(KEY)||"{}")}catch(e){}
function save(){try{localStorage.setItem(KEY,JSON.stringify(dec))}catch(e){}}
const sel=document.getElementById("lin");D.lineages.forEach((l,i)=>{const o=document.createElement("option");o.value=i;o.textContent=l.name;sel.appendChild(o)});
function hov(p){const g=p.genes.filter(x=>x.lit);let t="<b>"+p.id+"</b> ("+p.set+") "+p.span+"<br>"+p.genes.length+" genes, "+g.length+" with literature support";
 g.slice(0,12).forEach(x=>{t+="<br>"+x.gene+": "+(x.desc||"").slice(0,45)+" ["+x.fam+"]"});return t}
function draw(i){const L=D.lineages[i];const cols=["#999","#444"];
 const tr=[{x:L.c2.x,y:L.c2.y,mode:"markers",type:"scattergl",marker:{size:3,color:L.c2.band.map(b=>cols[b])},hoverinfo:"skip",yaxis:"y"},
  {x:L.ls.x,y:L.ls.y,mode:"markers",type:"scattergl",marker:{size:3,color:L.ls.band.map(b=>cols[b])},hovertemplate:"local score %{y}<extra></extra>",yaxis:"y2"}];
 const m1=Math.max(...L.c2.y)*1.08,m2=Math.max(...L.ls.y)*1.08,dy=m2*0.06;
 Object.keys(D.set_col).forEach(t=>{const ps=L.peaks.filter(p=>p.set===t);if(!ps.length)return;
  tr.push({x:ps.map(p=>p.x),y:ps.map(p=>p.ls+dy),mode:"markers+text",type:"scatter",text:ps.map(p=>p.genes.length?p.id:""),textposition:"top center",
   textfont:{size:10,color:D.set_col[t]},marker:{symbol:"triangle-down",size:12,color:ps.map(p=>dec[p.id]==="drop"?"#fff":D.set_col[t]),line:{color:"#000",width:0.5}},
   customdata:ps.map(p=>L.peaks.indexOf(p)),hovertext:ps.map(hov),hoverinfo:"text",yaxis:"y2",name:t})});
 const shapes=L.peaks.flatMap(p=>["y","y2"].map(ax=>({type:"rect",xref:"x",yref:ax+" domain",x0:Math.min(p.lo,p.x-0.15),x1:Math.max(p.hi,p.x+0.15),y0:0,y1:1,fillcolor:D.set_col[p.set],opacity:0.3,line:{width:0},layer:"below"})));
 D.chrs.forEach((c,k)=>{if(k%2)shapes.push({type:"rect",xref:"x",yref:"paper",x0:c.lo,x1:c.hi,y0:0,y1:1,fillcolor:"#f3f3f3",opacity:0.6,line:{width:0},layer:"below"})});
 Plotly.newPlot("p",tr,{showlegend:false,hovermode:"closest",margin:{l:60,r:10,t:30,b:40},shapes,
  xaxis:{tickvals:D.chrs.map(c=>(c.lo+c.hi)/2),ticktext:D.chrs.map(c=>c.chr),zeroline:false},
  yaxis:{domain:[0.45,1],title:L.c2lab,range:[0,m1*1.15]},yaxis2:{domain:[0,0.38],title:"C2 local score (per RAD tag)",range:[0,m2*1.25]}},{responsive:true});
 document.getElementById("p").on("plotly_click",e=>{const pt=e.points.find(q=>q.customdata!==undefined);if(pt)side(L,L.peaks[pt.customdata])})}
function side(L,p){const s=document.getElementById("side");
 let h="<h3 style=\'margin:4px 0;color:"+D.set_col[p.set]+"\'>"+p.id+" &middot; "+p.set+"</h3><div>"+p.span+(p.n_pod!==null?"<br>SNPs &gt; POD 99.9 %: "+p.n_pod+" (C2 max "+p.c2_max.toFixed(1)+")":"")+(p.ls!==null?"<br>local score "+p.ls.toFixed(2)+(p.p_chr!==null?", p(chr) "+p.p_chr.toFixed(4):""):"")+"<br>D13: "+(p.d13||"-")+"</div>";
 h+="<p><label><input type=radio name=d value=keep "+(dec[p.id]!=="drop"?"checked":"")+"> keep</label> <label><input type=radio name=d value=drop "+(dec[p.id]==="drop"?"checked":"")+"> drop</label></p>";
 h+="<p><b>"+p.genes.filter(x=>x.lit).length+" literature-supported</b> of "+p.genes.length+" genes (bold = literature, grey = TE-like)</p>";
 p.genes.forEach(x=>{h+="<div class=\'g "+(x.lit?"lit":"")+(x.te?" te":"")+"\'>"+x.gene+" <span style=font-weight:normal>("+x.dist+" kb)</span><br><span style=font-weight:normal>"+(x.desc||"")+"</span>"+(x.lit?"<div class=fam>"+x.fam+" &rarr; "+x.trait+" ["+x.src+"]</div>":"")+"</div>"});
 h+="<hr><button id=cp>Copy decisions</button><textarea id=out readonly></textarea>";s.innerHTML=h;
 s.querySelectorAll("input[name=d]").forEach(r=>r.onchange=()=>{dec[p.id]=r.value;save();draw(sel.value);side(L,p)});
 document.getElementById("cp").onclick=()=>{const t=Object.entries(dec).map(([k,v])=>k+"\\t"+v).join("\\n");document.getElementById("out").value=t;try{navigator.clipboard.writeText(t)}catch(e){}}}
sel.onchange=()=>{draw(sel.value);document.getElementById("side").innerHTML="<p>Click a triangle.</p>"};draw(0);
</script></body></html>')
f <- out_dir(paste0("c2only_peaks_interactive", sfx, ".html"))
writeLines(html, f, useBytes = TRUE)
message(sprintf("%s (%.1f MB)", f, file.size(f) / 1e6))
message("c2_panel.R completed successfully")
