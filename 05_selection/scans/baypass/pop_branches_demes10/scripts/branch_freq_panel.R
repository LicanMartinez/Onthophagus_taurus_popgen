# branch_freq_panel.R  Allele-frequency trajectories over the 10 demes (demes10) at the country-level ZCA peaks (zca_aus, zca_usa;
# local-score peaks at 95 and 99 %), to see how the SNPs move on the focal country's branch, deme by deme.
# SNPs = those inside the peak above the genomic 99.9 % of the country's ZCA E[z^2] (the red SNPs of the zooms); a peak
# with none gets its 3 highest, dashed. Allele = the one more frequent in the focal country than in the other 6 demes
# (pooled counts). X: haploid-male counts as in BayPass. Same layout and colours as shared_scripts/c2_freq_panel.R.
# Curated windows (files/c2only/c2_peak_curation.tsv) and extra windows (zoom_extra.tsv) as in the zooms.
# Inputs:  pop_contrasts/files/{snps.tsv, pops.txt, geno_*_c*.txt} ; files/{baypass_snps_zca.tsv.gz, c2only/c2_peaks.tsv,
#          c2only/c2_candidate_genes.tsv}
# Outputs: accessory_plots/branch_freq_panel_demes.png ; files/c2only/branch_peak_snp_freqs.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_freq_panel.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
D <- "05_selection/scans/baypass/zz_exploratory/deme_sets/demes10/files"; B <- "05_selection/scans/baypass/pop_branches_demes10"
pops <- readLines(file.path(D, "pops.txt"))
rng <- c(Spain = "Spain", France = "France", Italy_A = "Italy", Italy_B = "Italy", Australia_West = "Australia", Australia_East = "Australia",
         Australia_Canberra = "Australia", USA_Florida = "USA", USA_east = "USA", USA_midWest = "USA")
foc <- c(zca_aus = "Australia", zca_usa = "USA")
pop_fill <- c(Spain = "#FF4040", France = "#FFB90F", Italy_A = "#FFFF00", Italy_B = "#CDCD00", Australia_West = "#68228A", Australia_East = "#E066FF",
              Australia_Canberra = "#C71585", USA_Florida = "darkgreen", USA_east = "#32CD32", USA_midWest = "#7FFF00")
pk <- fread(file.path(B, "files/c2only/c2_peaks.tsv"), colClasses = c(chr = "character"))[lineage %in% names(foc) & criterion == "local score"]
# curated window (c2_peak_curation.tsv) replaces the excursion; extra windows (zoom_extra.tsv) get their own panel
cf <- file.path(B, "files/c2only/c2_peak_curation.tsv")
if (file.exists(cf)) { cu <- fread(cf); i <- match(pk$peak, cu$auto_id); k <- !is.na(i); pk$start[k] <- cu$under_start[i[k]]; pk$end[k] <- cu$under_end[i[k]] }
ze <- file.path(B, "files/c2only/zoom_extra.tsv")
zx <- if (file.exists(ze)) fread(ze, colClasses = c(chr = "character"), encoding = "UTF-8") else NULL
if (!is.null(zx)) pk <- rbind(pk, zx[, .(lineage, peak, chr, start, end, sig99 = TRUE)], fill = TRUE)
gn <- fread(file.path(B, "files/c2only/c2_candidate_genes.tsv"), fill = TRUE)[lineage %in% names(foc) & lit_family != ""]
# title = the curated label (c2_peak_curation.tsv) or else the nearest gene with a literature family, by name and
# distance; never the family name alone (a family like "clock genes (timeless, period, ...)" names genes not present)
cu0 <- file.path(B, "files/c2only/c2_peak_curation.tsv"); cu0 <- if (file.exists(cu0)) fread(cu0, encoding = "UTF-8") else data.table(auto_id = character(0), cherry_labels = character(0))
pk[, lab := sapply(peak, function(p) { k <- match(p, cu0$auto_id)   # window_label: the label of the curated window alone (the manhattan label may name a second window)
  if (!is.na(k)) { w <- if (!is.null(cu0$window_label) && cu0$window_label[k] != "") cu0$window_label[k] else cu0$cherry_labels[k]; if (w != "") return(paste0("\n", w)) }
  if (!is.null(zx) && p %in% zx$peak) return(paste0("\n", zx$cherry_labels[match(p, zx$peak)]))
  g <- gn[peak == p][order(dist_peak_kb)]; if (!nrow(g)) return("")
  paste0("\n", substr(sub(" isoform X\\d+$", "", g$OT2_description[1]), 1, 45), " (", g$dist_peak_kb[1], " kb)") })]
bp <- fread(file.path(B, "files/baypass_snps_zca.tsv.gz"))
s <- fread(file.path(D, "snps.tsv"))

sel <- rbindlist(lapply(seq_len(nrow(pk)), function(i) { p <- pk[i]
  x <- bp[CHROM == p$chr & POS >= p$start & POS <= p$end]
  x[, `:=`(stat = get(paste0("C2_", p$lineage)), sig = get(paste0("pod999_C2_", p$lineage)) %in% TRUE)]
  top <- x[sig == TRUE]; strong <- TRUE
  if (!nrow(top)) { top <- x[order(-stat)][1:min(3, .N)]; strong <- FALSE }
  top[, .(peak = p$peak, lineage = p$lineage, sig99 = p$sig99, CHROM, POS, comp, stat, strong)] }))
sel <- merge(sel, s[, .(CHROM, POS, comp, chunk, idx)], by = c("CHROM", "POS", "comp"))
cnt <- rbindlist(lapply(split(sel, by = c("comp", "chunk")), function(x) {
  f <- if (x$comp[1] == "auto") sprintf("geno_auto_c%d.txt", x$chunk[1]) else sprintf("geno_%s_c1.txt", x$comp[1])
  g <- as.matrix(fread(file.path(D, f), header = FALSE))[x$idx, , drop = FALSE]
  a <- g[, seq(1, 2 * length(pops), 2), drop = FALSE]; n <- a + g[, seq(2, 2 * length(pops), 2), drop = FALSE]
  rbindlist(lapply(seq_len(nrow(x)), function(r) data.table(x[r, .(peak, lineage, sig99, CHROM, POS, stat, strong)],
                                                            pop = pops, a = a[r, ], n = n[r, ]))) }))
cnt[, range := rng[pop]]
pol <- cnt[, { f <- foc[[lineage[1]]]; fi <- sum(a[range == f]) / sum(n[range == f]); fo <- sum(a[range != f]) / sum(n[range != f])
  .(flip = fi < fo) }, by = .(peak, CHROM, POS)]
cnt <- merge(cnt, pol, by = c("peak", "CHROM", "POS")); cnt[flip == TRUE, a := n - a]
cnt[, `:=`(snp = paste0(CHROM, ":", POS), freq = a / n)]
fwrite(cnt[, .(peak, lineage, snp, stat = round(stat, 2), strong, pop, range, a, n, freq = round(freq, 3))],
       file.path(B, "files/c2only/branch_peak_snp_freqs.tsv"), sep = "\t")

# published ids (A1.., N1..; branch_ids.R) in the titles and as the panel order; extra windows keep theirs (A4b)
pk[, pid := if (exists("cu")) fifelse(is.na(match(peak, cu$auto_id)), peak, cu$peak[match(peak, cu$auto_id)]) else peak]
ids <- pk[order(substr(pid, 1, 1) == "N", as.integer(gsub("\\D", "", pid)), pid)]$peak
ttl <- pk[, setNames(sprintf("%s  %s:%.2f Mb (%d SNP%s%s)%s%s", pid, chr, start / 1e6,
  sapply(peak, function(p) uniqueN(cnt[peak == p]$snp)), ifelse(sapply(peak, function(p) uniqueN(cnt[peak == p]$snp)) == 1, "", "s"),
  ifelse(sapply(peak, function(p) all(!cnt[peak == p]$strong)), ", top", ""), ifelse(sig99, "", " [95 %]"), lab), peak)]
cnt[, `:=`(x = factor(pop, levels = pops), pk = factor(ttl[peak], levels = ttl[ids]))]
lab_d <- c("Spain", "France", "Italy A", "Italy B", "Aus W", "Aus E", "Canberra", "USA FL", "USA east", "USA MW")
# as shared_scripts/c2_freq_panel.R: Australia and USA demes shaded, dashed limits, few grid lines, titles in the colour
# of the country the peak was detected in
bg <- data.table(xmin = c(4.5, 7.5), xmax = c(7.5, 10.5), fill = c("#C9B3EE", "#B3DFA8"))
lcol <- c(zca_aus = "#7A5CB0", zca_usa = "#3F8F3A")
g <- ggplot(cnt, aes(x, freq, group = snp)) +
  geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill), alpha = 0.5, inherit.aes = FALSE) + scale_fill_identity() +
  geom_vline(xintercept = c(4.5, 7.5), linetype = "dashed", linewidth = 0.35, colour = "grey30") +
  geom_line(aes(colour = lineage, linetype = strong), linewidth = 0.45, alpha = 0.75) +
  ggnewscale::new_scale_fill() +
  geom_point(aes(fill = pop), shape = 21, colour = "black", stroke = 0.35, size = 2.2) +
  scale_fill_manual(values = pop_fill, guide = "none") + scale_colour_manual(values = lcol, guide = "none") +
  scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") +
  scale_x_discrete(labels = lab_d, drop = FALSE) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  ggh4x::facet_wrap2(~pk, ncol = 3, strip = ggh4x::strip_themed(text_x = ggh4x::elem_list_text(
    colour = ifelse(pk$lineage[match(ids, pk$peak)] == "zca_aus", "#5B2A93", "#2E6B2A")))) +
  labs(x = NULL, y = "Frequency of the allele raised in the focal country") +
  theme_bw(10) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                       strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8),
                       axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(B, "accessory_plots/branch_freq_panel_demes.png"), g, width = 8.5, height = 2.4 * ceiling(length(ids) / 3) + 0.6, dpi = 300, bg = "white")
message("branch_freq_panel.R completed successfully")
