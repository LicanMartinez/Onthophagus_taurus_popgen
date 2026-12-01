# rna_zca_manhattan.R  Manhattans of the RNA-seq ZCA (rna_zca.R; PRJNA594858, IT / WA / NC, own 3 x 3 Omega): per SNP
# E[z^2] of WA (stands for Australia) and NC (North America), and its local score hanging below, as the RAD manhattans
# of pop_branches (c2_panel.R with OT_LS_LINE / OT_C2_LAB_ABOVE).
# Local score as pop_contrasts_rnaseq_snps/scripts/rna_baypass_results.R: units = gene (first gene model overlapping
# the SNP), else tags by gaps <= 1 kb (RNA SNPs of one transcript are linked, so a unit plays the role of a RAD tag);
# unit p = Sidak of its smallest genomic empirical p; score -log10 p - 1; Lindley along each chromosome; per-chromosome
# null on i.i.d. uniform unit p (2000 draws); peaks = excursions above the 95 / 99 % null, ids RA1.. / RN1.. along the
# genome. Every chromosome uses the autosomal Omega (chr8 = X included, as in rna_zca.R).
# Shaded in each block: the RAD ZCA peak windows of that country (files/c2only/c2_peak_curation.tsv, zoom_extra.tsv).
# Inputs:  ../files/rna_zca_snps.tsv.gz ; ../files/c2only/{c2_peak_curation, zoom_extra}.tsv ; shared_files/genes/genes.tsv
# Outputs: RNA/rna_zca_manhattan_hanging{,_blue}.png ; RNA/files/{rna_zca_units.tsv.gz, rna_zca_localscore_null.tsv,
#          rna_zca_peaks.tsv}
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/RNA/scripts/rna_zca_manhattan.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
B <- "05_selection/scans/baypass/pop_branches_demes10"; O <- file.path(B, "RNA"); dir.create(file.path(O, "files"), showWarnings = FALSE)
set.seed(1); xi <- 1; nsim <- 2000; tag_gap <- 1e3; thr_s <- 0.001
lin <- c(Australia = "WA", `North America` = "NC"); rad_lin <- c(Australia = "zca_aus", `North America` = "zca_usa")
sidak <- function(p) 1 - (1 - min(p))^length(p)
lindley <- function(s) { L <- numeric(length(s)); l <- 0; for (i in seq_along(s)) { l <- max(0, l + s[i]); L[i] <- l }; L }

snp <- fread(file.path(B, "files/rna_zca_snps.tsv.gz"), select = c("CHROM", "POS", "z2_WA", "z2_NC", "p_WA", "p_NC"))
# --- units: genes, else 1 kb tags (as rna_baypass_results.R) -------------------------------------------------------
genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
gi <- genes[, .(chr, gs = start, ge = end, id)]; setkey(gi, chr, gs, ge)
snp[, `:=`(p0 = POS, p1 = POS)]
ov <- foverlaps(snp[, .(CHROM, p0, p1, r = .I)], gi, by.x = c("CHROM", "p0", "p1"), by.y = c("chr", "gs", "ge"), nomatch = NULL)
ov <- ov[order(r, gs)][, .SD[1], by = r]
snp[, gene := NA_character_][ov$r, gene := ov$id][, c("p0", "p1") := NULL]
setorder(snp, CHROM, POS)
snp[is.na(gene), tag := paste0(CHROM, ":t", cumsum(c(1, diff(POS) > tag_gap))), by = CHROM]
snp[, unit := fifelse(is.na(gene), tag, gene)][, tag := NULL]
un <- snp[, .(chr = CHROM[1], start = min(POS), end = max(POS), pos = as.integer(median(POS)), n_snps = .N, is_gene = !is.na(gene[1]),
              p_WA = sidak(p_WA), p_NC = sidak(p_NC)), by = unit][order(chr, start)]
chroms <- c(paste0("chr", 1:11), setdiff(sort(unique(un$chr)), paste0("chr", 1:11)))
chroms <- chroms[chroms %in% un$chr]
nl <- rbindlist(lapply(chroms, function(c) { n <- sum(un$chr == c); L <- numeric(nsim); M <- numeric(nsim)
  for (i in seq_len(n)) { L <- pmax(0, L - log10(runif(nsim)) - xi); M <- pmax(M, L) }
  data.table(chr = c, n_units = n, thr99 = quantile(M, 0.99), thr95 = quantile(M, 0.95), M = list(M)) }))
fwrite(nl[, !"M"], file.path(O, "files/rna_zca_localscore_null.tsv"), sep = "\t")
pk <- list()
for (L in names(lin)) { f <- lin[[L]]; sc <- -log10(un[[paste0("p_", f)]]) - xi
  un[, (paste0("ls_", f)) := ave(sc, chr, FUN = lindley)]
  for (c in chroms) { t <- un[chr == c]; ls <- t[[paste0("ls_", f)]]; ex <- cumsum(c(1, head(ls, -1) == 0)); n <- nl[chr == c]
    for (e in unique(ex)) { w <- which(ex == e); m <- w[which.max(ls[w])]; if (ls[m] <= n$thr95) next
      first <- w[ls[w] > 0][1]; idx <- first:m
      pk[[length(pk) + 1]] <- data.table(lineage = L, focal = f, chr = c, start = t$start[first], end = t$end[m], pos = t$pos[m],
        n_units = length(idx), genes = paste(t$unit[idx][t$is_gene[idx]], collapse = ","), local_score = ls[m], thr99 = n$thr99,
        p_chr = (1 + sum(n$M[[1]] >= ls[m])) / (nsim + 1), tier = if (ls[m] > n$thr99) "99 %" else "95 %") } } }
pk <- rbindlist(pk); pk[, o := match(chr, chroms)]; setorder(pk, lineage, o, start)
pk[, id := paste0(fifelse(lineage == "Australia", "RA", "RN"), seq_len(.N)), by = lineage][, o := NULL]
fwrite(un, file.path(O, "files/rna_zca_units.tsv.gz"), sep = "\t")
fwrite(pk, file.path(O, "files/rna_zca_peaks.tsv"), sep = "\t")
message(sprintf("%d units (%d genes); peaks: %s", nrow(un), sum(un$is_gene), paste(pk[, .N, by = .(lineage, tier)][, sprintf("%s %s: %d", lineage, tier, N)], collapse = "; ")))

# --- figure ---------------------------------------------------------------------------------------------------------
len <- snp[, .(len = max(POS)), by = CHROM][match(chroms, CHROM)]$len; names(len) <- chroms
off <- setNames(c(0, cumsum(len[-length(len)] + 2e6)), chroms); gx <- function(chr, x) (off[chr] + x) / 1e6
tier_col <- c(`99 %` = "#C00000", `95 %` = "#E07000")
tr <- c("ZCA\n(per SNP)", "ZCA local score\n(per gene / tag)")
pts <- rbindlist(lapply(names(lin), function(L) { f <- lin[[L]]
  snp[CHROM %in% chroms, .(lineage = L, track = tr[1], chr = CHROM, x = gx(CHROM, POS), y = get(paste0("z2_", f)), sig = get(paste0("p_", f)) < thr_s)] }))
lsd <- rbindlist(lapply(names(lin), function(L) { f <- lin[[L]]; n <- nl[match(un$chr, chr)]; y <- un[[paste0("ls_", f)]]
  un[, .(lineage = L, track = tr[2], chr, x = gx(chr, pos), y = y, tier = fifelse(y > n$thr99, "99 %", fifelse(y > n$thr95, "95 %", NA_character_)))] }))
fx <- function(d) d[, `:=`(lineage = factor(lineage, names(lin)), track = factor(track, tr), band = factor(match(chr, chroms) %% 2))]
fx(pts); fx(lsd)
ytop <- pts[, .(yt = max(y) * 1.15), by = lineage]
tri <- pk[, .(lineage = factor(lineage, names(lin)), track = factor(tr[1], tr), x = gx(chr, pos), tier, label = id)]
tri[, y := ytop$yt[match(lineage, ytop$lineage)]]
drop <- rbind(tri[, .(lineage, track, x, tier, y)], pk[, .(lineage = factor(lineage, names(lin)), track = factor(tr[2], tr), x = gx(chr, pos), tier, y = local_score)])
# RAD ZCA peak windows of each country, shaded in its block
cu <- fread(file.path(B, "files/c2only/c2_peak_curation.tsv"), encoding = "UTF-8")[, .(lineage, peak, chr, start = under_start, end = under_end)]
ze <- file.path(B, "files/c2only/zoom_extra.tsv"); if (file.exists(ze)) cu <- rbind(cu, fread(ze, encoding = "UTF-8")[, .(lineage, peak, chr, start, end)])
cu <- cu[chr %in% chroms][, lineage := factor(names(rad_lin)[match(lineage, rad_lin)], names(lin))]
rad <- rbind(cu[, .(lineage, track = factor(tr[1], tr), x0 = gx(chr, start), x1 = gx(chr, end))], cu[, .(lineage, track = factor(tr[2], tr), x0 = gx(chr, start), x1 = gx(chr, end))])
xs <- scale_x_continuous(breaks = gx(chroms, len / 2), labels = chroms, expand = c(0.01, 0))
nud <- function(t) { t[, `:=`(hj = 0.5, dx = 0)]; t[order(lineage, x), gapl := c(Inf, diff(x)), by = lineage]
  t[order(lineage, x), gapr := c(diff(x), Inf), by = lineage]
  t[gapr < 8, `:=`(hj = 1, dx = -0.6)]; t[gapl < 8 & hj == 0.5, `:=`(hj = 0, dx = 0.6)]; t }   # neighbours closer than 8 Mb: pushed apart
# peaks closer than 5 Mb (the chr5 inversion) share one label "RN2-RN8" at their mean position, coloured by the best tier
tri[order(lineage, x), cl := cumsum(c(1, diff(x) > 5)), by = lineage]
tri <- tri[, .(track = track[1], x = mean(x), y = y[1], tier = if (any(tier == "99 %")) "99 %" else "95 %",
               label = if (.N > 1) paste0(label[1], "\u2013", label[.N]) else label), by = .(lineage, cl)][, cl := NULL]
tri <- nud(tri)
for (blue in c(FALSE, TRUE)) {
  bandcol <- if (blue) c(`0` = "#6E96B8", `1` = "#2F5F88") else c(`0` = "grey42", `1` = "grey18")
  g <- ggplot(pts, aes(x, y)) +
    geom_rect(data = rad, aes(xmin = x0 - 0.15, xmax = x1 + 0.15, ymin = -Inf, ymax = Inf), fill = "#F4C7C3", alpha = 0.6, inherit.aes = FALSE) +
    geom_segment(data = drop, aes(x = x, xend = x, y = 0, yend = y, colour = tier), linewidth = 0.35, alpha = 0.6) +
    scale_colour_manual(values = tier_col, guide = "none") + ggnewscale::new_scale_colour() +
    geom_point(data = pts[sig == FALSE], aes(colour = band), size = 0.5, show.legend = FALSE) +
    scale_colour_manual(values = c(`0` = "grey42", `1` = "grey18")) + ggnewscale::new_scale_colour() +
    geom_point(data = pts[sig == TRUE], colour = "red", size = 0.8) +
    geom_line(data = lsd[order(lineage, x)], aes(group = interaction(lineage, chr), colour = band), linewidth = 0.3, show.legend = FALSE) +
    scale_colour_manual(values = bandcol) + ggnewscale::new_scale_colour() +
    geom_point(data = lsd[!is.na(tier)], aes(fill = tier), shape = 21, colour = "black", stroke = 0.25, size = 1.8) +
    geom_point(data = tri, aes(x, y, fill = tier), shape = 25, size = 3.2, colour = "black", stroke = 0.2) +
    geom_text(data = tri, aes(x + dx, y * 1.05, label = label, colour = tier, hjust = hj), vjust = 0, size = 2.8) +
    scale_colour_manual(values = tier_col, guide = "none") +
    scale_fill_manual(values = tier_col, breaks = names(tier_col), name = "local-score support", na.translate = FALSE) +
    guides(fill = guide_legend(override.aes = list(shape = 25))) +
    ggh4x::facet_nested(lineage + track ~ ., scales = "free_y", switch = "y",
                        strip = ggh4x::strip_nested(by_layer_y = FALSE,
                          background_y = ggh4x::elem_list_rect(fill = c("#DCD0F0", "#CFE8C8", rep(NA, 4)), colour = c("grey40", "grey40", rep(NA, 4))),
                          text_y = ggh4x::elem_list_text(size = c(12.5, 12.5, rep(10, 4)), face = c("bold", "bold", rep("plain", 4))))) +
    ggh4x::facetted_pos_scales(y = list(track == tr[1] ~ scale_y_continuous(expand = expansion(mult = c(0.02, 0.2))),
                                        track == tr[2] ~ scale_y_reverse(expand = expansion(mult = c(0.05, 0)), labels = function(b) ifelse(b == 0, "", b)))) +
    ggh4x::force_panelsizes(rows = c(1, 0.7, 1, 0.7)) + xs + labs(x = NULL, y = NULL,
      caption = "RNA-seq SNPs (PRJNA594858): WA stands for Australia, NC for North America; red = genomic top 0.1 %; shaded = RAD ZCA peak windows") +
    theme_bw(11) + theme(legend.position = "bottom", panel.grid = element_blank(), strip.placement = "outside", strip.background = element_blank(),
                         strip.text.y.left = element_text(angle = 90), axis.text.x = element_text(angle = 45, hjust = 1),
                         panel.spacing.y = unit(c(0, 4, 0), "mm"), plot.caption = element_text(size = 8, colour = "grey30"))
  ggsave(file.path(O, paste0("rna_zca_manhattan_hanging", if (blue) "_blue", ".png")), g, width = 10.2, height = 7.5, dpi = 300, bg = "white")
}
message("rna_zca_manhattan.R completed successfully")
