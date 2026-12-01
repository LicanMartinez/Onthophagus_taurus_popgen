# c2_freq_panel.R  Allele-frequency trajectories of the strongest SNPs of each curated C2 peak, one panel per peak in
# the grid of c2only_zooms_panel.png (Australia first, then North America, 3 columns).
# SNPs = those inside the curated interval (c2_peak_curation.tsv) above POD 99.9 % for the lineage's source contrast
# (Australia vs Italy, USA vs Australia): the red SNPs of the zooms. A peak with none gets its 3 highest-C2 SNPs, dashed.
# Allele = the one more frequent in the invader than in its source (pooled counts), so every line shows the direction
# of the change. Two versions: the 9 demes (Spain, France, Italy, Australia W/E/Canberra, USA Florida/east/midWest) and
# merged ranges (Spain, France, Italy, Australia, USA; pooled allele counts). X: haploid-male counts as in BayPass.
# Inputs:  pop_contrasts/files/{snps.tsv, pops.txt, geno_*_c*.txt, baypass_snps.tsv.gz, c2only/c2_peak_curation.tsv}
# Outputs: pop_contrasts/c2only_freq_panel_demes.png (canonical) ; pop_contrasts/other_plots/c2only_freq_panel_ranges.png, c2only_hapfreq_panel_*.png (exploratory) ;
#          pop_contrasts/files/c2only/c2_peak_snp_freqs.tsv, c2_peak_hap_freqs.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_freq_panel.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
D <- "05_selection/scans/baypass/pop_contrasts/files"
pops <- readLines(file.path(D, "pops.txt"))
rng <- c(Spain = "Spain", France = "France", Italy = "Italy", Australia_West = "Australia", Australia_East = "Australia",
         Australia_Canberra = "Australia", USA_Florida = "USA", USA_east = "USA", USA_midWest = "USA")
src <- list(Australia = list(c2 = "aus_vs_italy", inv = "Australia", src = "Italy", col = "#7A5CB0"),
            `North America` = list(c2 = "usa_vs_aus", inv = "USA", src = "Australia", col = "#3F8F3A"))
cur <- fread(file.path(D, "c2only/c2_peak_curation.tsv"), encoding = "UTF-8")
cl_sp <- ifelse(is.na(cur$cherry_labels) | cur$cherry_labels == "", "", paste0("  ", cur$cherry_labels))   # no label when no gene fits a literature family
bp <- fread(file.path(D, "baypass_snps.tsv.gz"))[!(comp == "chr5" & omega == "chr5")]
s <- fread(file.path(D, "snps.tsv"))

# --- SNPs per peak -------------------------------------------------------------------------------------------------
sel <- rbindlist(lapply(seq_len(nrow(cur)), function(i) { p <- cur[i]; L <- src[[p$lineage]]
  x <- bp[CHROM == p$chr & POS >= p$under_start & POS <= p$under_end]
  x[, `:=`(c2 = get(paste0("C2_", L$c2)), pod = get(paste0("pod999_C2_", L$c2)) %in% TRUE)]
  top <- x[pod == TRUE]; strong <- TRUE
  if (!nrow(top)) { top <- x[order(-c2)][1:min(3, .N)]; strong <- FALSE }
  top[, .(peak = p$peak, lineage = p$lineage, label = p$cherry_labels, CHROM, POS, comp, c2, strong)] }))

# --- counts from the BayPass count files ---------------------------------------------------------------------------
sel <- merge(sel, s[, .(CHROM, POS, comp, chunk, idx)], by = c("CHROM", "POS", "comp"))
cnt <- rbindlist(lapply(split(sel, by = c("comp", "chunk")), function(x) {
  f <- if (x$comp[1] == "auto") sprintf("geno_auto_c%d.txt", x$chunk[1]) else sprintf("geno_%s_c1.txt", x$comp[1])
  g <- as.matrix(fread(file.path(D, f), header = FALSE))[x$idx, , drop = FALSE]
  a <- g[, seq(1, 18, 2), drop = FALSE]; n <- a + g[, seq(2, 18, 2), drop = FALSE]
  rbindlist(lapply(seq_len(nrow(x)), function(r) data.table(x[r, .(peak, lineage, label, CHROM, POS, c2, strong)],
                                                            pop = pops, a = a[r, ], n = n[r, ]))) }))
# polarize: allele more frequent in the invader range than in its source range (pooled)
cnt[, range := rng[pop]]
pol <- cnt[, { L <- src[[lineage[1]]]; fi <- sum(a[range == L$inv]) / sum(n[range == L$inv])
  fs <- sum(a[range == L$src]) / sum(n[range == L$src]); .(flip = fi < fs) }, by = .(peak, CHROM, POS)]
cnt <- merge(cnt, pol, by = c("peak", "CHROM", "POS"))
cnt[flip == TRUE, a := n - a]
cnt[, snp := paste0(CHROM, ":", POS)]
fwrite(cnt[, .(peak, lineage, snp, c2 = round(c2, 2), strong, pop, range, a, n, freq = round(a / n, 3))],
       file.path(D, "c2only/c2_peak_snp_freqs.tsv"), sep = "\t")

# --- figure: one panel per peak, grid as c2only_zooms_panel.png ------------------------------------------------------
ids <- c(sort(cur[lineage == "Australia"]$peak), sort(cur[lineage == "North America"]$peak))
lev_d <- pops; lab_d <- c("Spain", "France", "Italy", "Aus W", "Aus E", "Canberra", "USA FL", "USA east", "USA MW")
ttl <- setNames(sprintf("%s%s (%d SNP%s%s)", cur$peak, cl_sp,
                        sapply(cur$peak, function(p) uniqueN(cnt[peak == p]$snp)),
                        ifelse(sapply(cur$peak, function(p) uniqueN(cnt[peak == p]$snp)) == 1, "", "s"),
                        ifelse(sapply(cur$peak, function(p) all(!cnt[peak == p]$strong)), ", top C2", "")), cur$peak)
# population colours of project_tools/config.R (global_pca_cols, aus_region_cols, usa_region_cols), copied here because
# the scan scripts do not source config.R
pop_fill <- c(Spain = "#FF4040", France = "#FFB90F", Italy = "#FFFF00", Australia = "#8A2BE2", USA = "#66CD00",
              Australia_West = "#68228A", Australia_East = "#E066FF", Australia_Canberra = "#C71585",
              USA_Florida = "darkgreen", USA_east = "#32CD32", USA_midWest = "#7FFF00")
draw <- function(d, lev, lab, file, w, ylab = "Frequency of the allele raised in the invader", hrow = 2.6) {
  d[, peak := factor(peak, levels = ids)]; d[, x := factor(grp, levels = lev)]
  rg <- c(rng, Australia = "Australia", USA = "USA")[lev]   # range of each x level (demes or merged ranges)
  first <- function(r) min(which(rg == r)) - 0.5; last <- function(r) max(which(rg == r)) + 0.5
  bg <- data.table(xmin = c(first("Australia"), first("USA")), xmax = c(last("Australia"), last("USA")),
                   fill = c("#C9B3EE", "#B3DFA8"))
  g <- ggplot(d, aes(x, freq, group = snp)) +
    geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill), alpha = 0.5, inherit.aes = FALSE) +
    scale_fill_identity() +
    geom_vline(xintercept = c(first("Australia"), first("USA")), linetype = "dashed", linewidth = 0.35, colour = "grey30") +
    geom_line(aes(colour = lineage, linetype = strong), linewidth = 0.45, alpha = 0.75) +
    ggnewscale::new_scale_fill() +
    geom_point(aes(fill = grp), shape = 21, colour = "black", stroke = 0.35, size = 2.4) +
    scale_fill_manual(values = pop_fill, guide = "none") +
    scale_colour_manual(values = sapply(src, `[[`, "col"), guide = "none") +
    scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") +
    scale_x_discrete(labels = lab, drop = FALSE) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    # panel titles in the colour of the lineage the peak was detected in (dark violet = Australia, dark green = USA)
    ggh4x::facet_wrap2(~ peak, ncol = 3, drop = FALSE, labeller = as_labeller(ttl),
                       strip = ggh4x::strip_themed(text_x = ggh4x::elem_list_text(
                         colour = ifelse(cur$lineage[match(ids, cur$peak)] == "Australia", "#5B2A93", "#2E6B2A")))) +
    labs(x = NULL, y = ylab) +
    theme_bw(10) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                         strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
                         axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(dirname(D), file), g, width = w, height = hrow * ceiling(length(ids) / 3) + 0.6, dpi = 300, bg = "white")
}
draw(cnt[, .(peak, lineage, snp, strong, grp = pop, freq = a / n)], lev_d, lab_d, "c2only_freq_panel_demes.png", 8, hrow = 2.3)   # canonical
rr <- cnt[, .(freq = sum(a) / sum(n)), by = .(peak, lineage, snp, strong, grp = range)]
draw(rr, c("Spain", "France", "Italy", "Australia", "USA"), c("Spain", "France", "Italy", "Australia", "USA"), "other_plots/c2only_freq_panel_ranges.png", 8.5)   # exploratory
print(cnt[, .(n_snps = uniqueN(snp), strong = all(strong)), by = peak])

# --- haplotype version: Stacks RAD loci (the haplotypes RADpainter uses) -------------------------------------------
# Loci = those holding the SNPs of the RAD tags inside the curated interval whose local score exceeds the chromosome's
# 90 % null quantile (c2_tags.tsv.gz, c2_localscore_null.tsv). Haplotypes identical in state at one SNP can differ by
# descent across the locus. Per locus, the haplotype whose pooled frequency rises most from the source range to the
# invader range is drawn (one line per locus; the haplotype is that locus's "allele raised in the invader").
P <- "00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192"
tg <- fread(file.path(D, "c2only/c2_tags.tsv.gz")); nl <- fread(file.path(D, "c2only/c2_localscore_null.tsv"))
tg <- merge(tg, nl[, .(chr, thr90)], by = "chr")
st <- fread(file.path(P, "populations.sumstats.tsv"), select = 1:3, skip = "# Locus ID", col.names = c("locus", "chr", "bp"))
st <- unique(st)
pm <- fread("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9.txt", header = FALSE, col.names = c("sample", "pop"))
loc <- rbindlist(lapply(seq_len(nrow(cur)), function(i) { pk <- cur[i]   # not "p": a column of tg
  t <- tg[lineage == pk$lineage & chr == pk$chr & end >= pk$under_start & start <= pk$under_end & ls > thr90]
  l <- unique(st[chr == pk$chr][t, on = .(bp >= start, bp <= end), nomatch = 0L, .(locus = x.locus)])
  if (nrow(l)) data.table(peak = pk$peak, lineage = pk$lineage, locus = l$locus) }))
hp <- fread(file.path(P, "populations.haplotypes.tsv"), skip = "# Catalog Locus ID")
setnames(hp, 1, "locus"); hp <- hp[locus %in% loc$locus]
hl <- melt(hp[, !"Cnt"], id.vars = "locus", variable.name = "sample", value.name = "gt")
hl <- hl[gt != "-" & gt != "consensus"][, .(hap = unlist(strsplit(gt, "/"))), by = .(locus, sample)]   # 2 copies per sample
hl <- merge(hl, pm, by = "sample")[, range := rng[pop]]
hc <- merge(hl[, .(a = .N), by = .(locus, pop, range, hap)], hl[, .(n = .N), by = .(locus, pop)], by = c("locus", "pop"))
hc <- merge(hc, loc, by = "locus", allow.cartesian = TRUE)
rt <- unique(hc[, .(locus, pop, range, n)])[, .(N = sum(n)), by = .(locus, range)]          # copies per range
ra <- merge(hc[, .(A = sum(a)), by = .(peak, lineage, locus, hap, range)], rt, by = c("locus", "range"))
best <- ra[, { L <- src[[lineage[1]]]; h <- unique(hap)
  fi <- sapply(h, function(x) sum(A[hap == x & range == L$inv]) / N[range == L$inv][1])
  fs <- sapply(h, function(x) sum(A[hap == x & range == L$src]) / N[range == L$src][1])
  .(hap = h[which.max(fi - fs)], dlt = max(fi - fs)) }, by = .(peak, locus)]
# every pop gets a frequency for the chosen haplotype (0 where it is absent)
pn <- unique(hc[, .(peak, lineage, locus, pop, range, n)])
hf <- merge(pn, best, by = c("peak", "locus"))
hf <- merge(hf, hc[, .(peak, locus, pop, hap, a)], by = c("peak", "locus", "pop", "hap"), all.x = TRUE)
hf[is.na(a), a := 0L]; hf[, `:=`(snp = paste0("locus ", locus), strong = TRUE)]
fwrite(hf[, .(peak, lineage, locus, hap, delta_inv_src = round(dlt, 3), pop, range, a, n, freq = round(a / n, 3))],
       file.path(D, "c2only/c2_peak_hap_freqs.tsv"), sep = "\t")
nh <- hf[, uniqueN(locus), by = peak]
ttl <- setNames(sprintf("%s%s (%d RAD loc%s)", cur$peak, cl_sp, nh$V1[match(cur$peak, nh$peak)],
                        ifelse(nh$V1[match(cur$peak, nh$peak)] == 1, "us", "i")), cur$peak)
yl <- "Frequency of the RAD haplotype raised in the invader"
# exploratory (Lican 2026-10-22: the SNP version is canonical) -> other_plots/
draw(hf[, .(peak, lineage, snp, strong, grp = pop, freq = a / n)], lev_d, lab_d, "other_plots/c2only_hapfreq_panel_demes.png", 10.2, yl)
draw(hf[, .(freq = sum(a) / sum(n)), by = .(peak, lineage, snp, strong, grp = range)], c("Spain", "France", "Italy", "Australia", "USA"),
     c("Spain", "France", "Italy", "Australia", "USA"), "other_plots/c2only_hapfreq_panel_ranges.png", 8.5, yl)
print(hf[, .(n_loci = uniqueN(locus), n_haps_mean = round(mean(n)), max_delta = round(max(dlt), 2)), by = peak])
message("c2_freq_panel.R completed successfully")
