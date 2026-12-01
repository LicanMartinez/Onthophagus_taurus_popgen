# chr5_inversion_tests.R  Is the chr5 block an inversion? Tests beyond the block PCA
# (chr5_local_pca.R) and the per-individual karyotype calls (chr5_karyotype_tracks.R):
#   1. Long-range LD on chr5. An inversion suppresses recombination between
#      arrangements, so in a sample mixing arrangements SNPs Mb apart are in LD;
#      within one homokaryotype that LD should collapse. Population structure or a
#      cold spot would keep the LD inside the homokaryotypes too.
#   2. Fst between homokaryotype groups along chr5 (A/A vs B/B, A/A vs C/C, B/B vs C/C
#      natives): plateau over the block, edges at the breakpoints; dips inside the
#      block flag exchange (double crossover / gene conversion).
#   3. Genome-wide uniqueness:
#      a. Within-Italy track: |cor(window PC1, chr5 block PC1)| in every window of the
#         genome, Italy only (A and B segregate there), so between-population
#         structure cannot drive it. Only chr5 should be high.
#      b. lostruct-style local PCA (Li & Ralph 2019) on the 51 natives: each window is
#         summarised by its rank-2 covariance approximation, windows are compared by
#         Frobenius distance and embedded by MDS. Inversions show up as long runs of
#         contiguous outlier windows.
#
# Inputs:  dir_pop_maf05/populations.snps.vcf ; 02_structure/chr5_inversion/{files,results}/karyotypes.tsv
# Outputs: 02_structure/chr5_inversion/{files,results}/ (ld, fst_karyotypes, lostruct -> results/accessory/)
#          ld_chr5.png, ld_chr5_summary.tsv, fst_karyotypes_chr5.png,
#          genome_italy_track.png, genome_lostruct_mds.png, genome_windows.tsv

source("project_tools/config.R")
files_dir <- "02_structure/chr5_inversion/files"   # tables
res_dir <- "02_structure/chr5_inversion/results"   # figures
acc_dir <- file.path(res_dir, "accessory")  # supporting tests, kept out of the main figures
blk <- c(2e6, 12e6); ld_bin <- 250e3; win_snps <- 100; min_chr_snps <- 300

# --- genotypes, whole genome ------------------------------------------------------
l <- readLines(file.path(dir_pop_maf05, "populations.snps.vcf"))
hdr <- strsplit(grep("^#CHROM", l, value = TRUE), "\t", fixed = TRUE)[[1]]
l <- l[!startsWith(l, "#")]
f <- strsplit(l, "\t", fixed = TRUE); rm(l)
chrom <- vapply(f, `[`, "", 1); pos <- as.integer(vapply(f, `[`, "", 2))
gt <- do.call(rbind, lapply(f, function(x) substr(x[10:length(x)], 1, 3))); rm(f)
G <- matrix(NA_real_, nrow(gt), ncol(gt))
G[gt == "0/0"] <- 0; G[gt == "0/1" | gt == "1/0"] <- 1; G[gt == "1/1"] <- 2; rm(gt)
samples <- hdr[10:length(hdr)]; colnames(G) <- samples
keep_chr <- names(which(table(chrom) >= min_chr_snps))
o <- which(chrom %in% keep_chr); o <- o[order(chrom[o], pos[o])]
chrom <- chrom[o]; pos <- pos[o]; G <- G[o, ]
message(sprintf("%d SNPs on %d chromosomes", nrow(G), length(keep_chr)))

meta <- read.table(file.path(files_dir, "karyotypes.tsv"), sep = "\t", header = TRUE)
meta <- meta[match(samples, meta$sample), ]; stopifnot(identical(meta$sample, samples))
native <- meta$Country %in% c("Spain", "France", "Italy")

impute <- function(m) { mu <- rowMeans(m, na.rm = TRUE); i <- which(is.na(m), arr.ind = TRUE)
  m[i] <- mu[i[, 1]]; m }

# --- 1. LD on chr5 -----------------------------------------------------------------
c5 <- chrom == "chr5"
subsets <- list(
  "Natives, all karyotypes" = native,
  "Natives A/A" = native & meta$karyo == "A/A",
  "Natives B/B" = native & meta$karyo == "B/B",
  "Invasives (all A/A)" = !native)
ld_bins <- list(); ld_sum <- list()
for (nm in names(subsets)) {
  s <- subsets[[nm]]; m <- G[c5, s, drop = FALSE]; p5 <- pos[c5]
  af <- rowMeans(m, na.rm = TRUE) / 2; cr <- rowMeans(!is.na(m))
  k <- pmin(af, 1 - af) >= 0.1 & cr >= 0.8
  m <- impute(m[k, , drop = FALSE]); p5 <- p5[k]
  r2 <- suppressWarnings(cor(t(m)))^2; r2[is.na(r2)] <- 0
  b <- floor(p5 / ld_bin)
  # mean r2 per bin pair
  bb <- expand.grid(i = seq_along(p5), j = seq_along(p5))
  bb <- bb[bb$i < bb$j, ]
  d <- data.frame(b1 = b[bb$i], b2 = b[bb$j], r2 = r2[cbind(bb$i, bb$j)],
                  dist = abs(p5[bb$j] - p5[bb$i]),
                  inblk = p5[bb$i] >= blk[1] & p5[bb$j] <= blk[2])
  ld_sum[[nm]] <- data.frame(subset = nm, n = sum(s), snps = length(p5),
    r2_inblock_gt1Mb = round(mean(d$r2[d$inblk & d$dist > 1e6]), 3),
    r2_inblock_lt50kb = round(mean(d$r2[d$inblk & d$dist < 5e4]), 3),
    r2_outside_gt1Mb = round(mean(d$r2[!d$inblk & d$dist > 1e6 & (p5[bb$j] < blk[1] | p5[bb$i] > blk[2])]), 3))
  agg <- d %>% group_by(b1, b2) %>% summarise(r2 = mean(r2), .groups = "drop")
  agg <- rbind(agg, data.frame(b1 = agg$b2, b2 = agg$b1, r2 = agg$r2))  # symmetric
  ld_bins[[nm]] <- data.frame(subset = sprintf("%s (n = %d, %d SNPs)", nm, sum(s), length(p5)), agg)
  rm(r2, d, bb)
}
ld_sum <- do.call(rbind, ld_sum); print(ld_sum)
write.table(ld_sum, file.path(files_dir, "ld_chr5_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ldb <- do.call(rbind, ld_bins); ldb$subset <- factor(ldb$subset, levels = unique(ldb$subset))
g_ld <- ggplot(ldb, aes((b1 + 0.5) * ld_bin / 1e6, (b2 + 0.5) * ld_bin / 1e6, fill = r2)) +
  geom_raster() + facet_wrap(~ subset, nrow = 1) +
  geom_vline(xintercept = blk / 1e6, linetype = "dashed", linewidth = 0.2) +
  geom_hline(yintercept = blk / 1e6, linetype = "dashed", linewidth = 0.2) +
  scale_fill_viridis_c(option = "inferno", direction = -1, limits = c(0, NA), name = expression(mean ~ r^2)) +
  coord_equal(expand = FALSE) +
  labs(x = "chr5 position (Mb)", y = "chr5 position (Mb)",
       title = sprintf("Linkage disequilibrium along chr5 (%.0f kb bins; SNPs with subset MAF >= 0.1)", ld_bin / 1e3)) +
  theme_bw(base_size = 8) + theme(panel.grid = element_blank())
for (ext in "png") ggsave(file.path(acc_dir, paste0("ld_chr5.", ext)), g_ld,
                                    width = 26, height = 8.5, units = "cm", dpi = 300)

# --- 2. Fst between homokaryotypes along chr5 ----------------------------------------
hudson <- function(m1, m2) {  # per-SNP Hudson numerator / denominator
  n1 <- 2 * rowSums(!is.na(m1)); n2 <- 2 * rowSums(!is.na(m2))
  p1 <- rowSums(m1, na.rm = TRUE) / n1; p2 <- rowSums(m2, na.rm = TRUE) / n2
  num <- (p1 - p2)^2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
  den <- p1 * (1 - p2) + p2 * (1 - p1)
  ok <- n1 >= 4 & n2 >= 4 & !is.na(num) & !is.na(den)
  list(num = ifelse(ok, num, 0), den = ifelse(ok, den, 0))
}
grp <- function(k) native & meta$karyo == k
cmp <- list("A/A vs B/B" = c("A/A", "B/B"), "A/A vs C/C" = c("A/A", "C/C"), "B/B vs C/C" = c("B/B", "C/C"))
p5 <- pos[c5]; st <- seq(1, sum(c5) - 50 + 1, by = 25)
fst <- do.call(rbind, lapply(names(cmp), function(nm) {
  h <- hudson(G[c5, grp(cmp[[nm]][1]), drop = FALSE], G[c5, grp(cmp[[nm]][2]), drop = FALSE])
  data.frame(pair = sprintf("%s (n = %d vs %d)", nm, sum(grp(cmp[[nm]][1])), sum(grp(cmp[[nm]][2]))),
             mid = vapply(st, function(s) mean(p5[c(s, s + 49)]), 0),
             fst = vapply(st, function(s) { i <- s:(s + 49); sum(h$num[i]) / sum(h$den[i]) }, 0))
}))
g_fst <- ggplot(fst, aes(mid / 1e6, fst, colour = pair)) +
  annotate("rect", xmin = blk[1] / 1e6, xmax = blk[2] / 1e6, ymin = -Inf, ymax = Inf, alpha = 0.06) +
  geom_line(linewidth = 0.4) +
  scale_colour_manual(values = c("#3567B0", "#C8423B", "#8E5CB5"), name = NULL) +
  labs(x = "chr5 position (Mb)", y = "Hudson Fst (50-SNP windows)",
       title = "Differentiation between homokaryotype groups (natives)") +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
for (ext in "png") ggsave(file.path(acc_dir, paste0("fst_karyotypes_chr5.", ext)), g_fst,
                                    width = 18, height = 8, units = "cm", dpi = 300)

# --- 3. genome-wide windows -----------------------------------------------------------
chr_ord <- keep_chr[order(suppressWarnings(as.integer(gsub("\\D", "", keep_chr))), keep_chr)]
wins <- do.call(rbind, lapply(chr_ord, function(ch) {
  i <- which(chrom == ch); st <- seq(1, length(i) - win_snps + 1, by = win_snps)
  data.frame(chrom = ch, from = i[st], to = i[st + win_snps - 1])
}))
wins$start <- pos[wins$from]; wins$end <- pos[wins$to]; wins$mid <- (wins$start + wins$end) / 2

# a. within-Italy |cor| with the chr5 block PC1 (Italy samples only)
it <- meta$Country == "Italy"
blk_pc <- function(s) {
  i <- which(c5 & pos >= blk[1] & pos <= blk[2])
  m <- impute(G[i, s, drop = FALSE]); m <- m[apply(m, 1, var) > 0, ]
  prcomp(t(m))$x[, 1]
}
it_ref <- blk_pc(it)
pc1_win <- function(rows, s) {
  m <- impute(G[rows, s, drop = FALSE]); m <- m[apply(m, 1, var) > 0, , drop = FALSE]
  if (nrow(m) < 10) return(rep(NA_real_, sum(s)))
  prcomp(t(m))$x[, 1]
}
wins$r_italy <- vapply(seq_len(nrow(wins)), function(w)
  abs(cor(pc1_win(wins$from[w]:wins$to[w], it), it_ref)), 0)

# b. lostruct-style MDS on natives
nat <- which(native)
lowrank <- function(rows) {
  m <- impute(G[rows, nat, drop = FALSE]); m <- m[apply(m, 1, var) > 0, , drop = FALSE]
  m <- m - rowMeans(m); C <- crossprod(m) / nrow(m)
  e <- eigen(C, symmetric = TRUE); v <- e$vectors[, 1:2]; lam <- e$values[1:2]
  M <- v %*% diag(lam) %*% t(v); M / sqrt(sum(lam^2))
}
W <- t(vapply(seq_len(nrow(wins)), function(w) c(lowrank(wins$from[w]:wins$to[w])),
              numeric(length(nat)^2)))
mds <- cmdscale(dist(W), k = 2)
wins$MDS1 <- mds[, 1]; wins$MDS2 <- mds[, 2]
# outliers: |MDS| beyond 3 robust SDs from the genome median
rz <- function(x) (x - median(x)) / mad(x)
wins$outlier <- abs(rz(wins$MDS1)) > 3 | abs(rz(wins$MDS2)) > 3
message("Outlier windows (lostruct MDS) by chromosome:"); print(table(wins$chrom, wins$outlier)[chr_ord, ])
message("Within-Italy |cor| with chr5 block PC1, median per chromosome:")
print(round(tapply(wins$r_italy, wins$chrom, median, na.rm = TRUE)[chr_ord], 2))
write.table(wins[, c("chrom", "start", "end", "mid", "r_italy", "MDS1", "MDS2", "outlier")],
            file.path(files_dir, "genome_windows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

wins$chrom <- factor(wins$chrom, levels = chr_ord)
gw_theme <- list(facet_grid(. ~ chrom, scales = "free_x", space = "free_x"),
  scale_x_continuous(breaks = NULL), theme_bw(base_size = 8),
  theme(panel.grid.minor = element_blank(), panel.spacing = unit(1, "pt"),
        strip.text = element_text(size = 6)))
g_it <- ggplot(wins, aes(mid / 1e6, r_italy, colour = chrom == "chr5")) +
  geom_point(size = 0.6) + gw_theme +
  scale_colour_manual(values = c("grey40", "#C8423B"), guide = "none") +
  labs(x = "Position (Mb)", y = "|cor(window PC1, chr5 block PC1)|",
       title = sprintf("Within-Italy local PCA vs the chr5 block (%d-SNP windows, n = %d)", win_snps, sum(it)))
for (ext in "png") ggsave(file.path(res_dir, paste0("genome_italy_track.", ext)), g_it,
                                    width = 24, height = 7, units = "cm", dpi = 300)
wl <- tidyr::pivot_longer(wins, c(MDS1, MDS2), names_to = "axis", values_to = "value")
g_md <- ggplot(wl, aes(mid / 1e6, value, colour = outlier)) +
  geom_point(size = 0.6) + gw_theme + facet_grid(axis ~ chrom, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = c("grey40", "#C8423B"), name = "Outlier (> 3 robust SD)") +
  labs(x = "Position (Mb)", y = "MDS coordinate",
       title = sprintf("lostruct-style local PCA, natives (n = %d), %d-SNP windows", length(nat), win_snps)) +
  theme(legend.position = "bottom")
for (ext in "png") ggsave(file.path(acc_dir, paste0("genome_lostruct_mds.", ext)), g_md,
                                    width = 24, height = 10, units = "cm", dpi = 300)

# --- 4. the anomaly: genome-wide Fst between native countries -------------------------
# Manuscript Fig. 1 of the chr5 story: every pair with Spain lifts the whole of chr5.
npair <- list("Italy vs Spain" = c("Italy", "Spain"), "France vs Spain" = c("France", "Spain"),
              "Italy vs France" = c("Italy", "France"))
fw <- 50
fst_g <- do.call(rbind, lapply(names(npair), function(nm) {
  a <- meta$Country == npair[[nm]][1]; b <- meta$Country == npair[[nm]][2]
  h <- hudson(G[, a, drop = FALSE], G[, b, drop = FALSE])
  do.call(rbind, lapply(chr_ord, function(ch) {
    i <- which(chrom == ch); st <- seq(1, length(i) - fw + 1, by = fw)
    data.frame(pair = sub(" vs ", "\nvs\n", nm), chrom = ch,
               mid = vapply(st, function(s) mean(pos[i[c(s, s + fw - 1)]]), 0),
               fst = vapply(st, function(s) { k <- i[s:(s + fw - 1)]; sum(h$num[k]) / sum(h$den[k]) }, 0))
  }))
}))
fst_g$pair <- factor(fst_g$pair, levels = unique(fst_g$pair))
message("Median window Fst, chr5 vs rest:")
print(fst_g %>% group_by(pair, chr5 = chrom == "chr5") %>% summarise(median = round(median(fst), 3), .groups = "drop"))
write.table(fst_g, file.path(files_dir, "fst_native_pairs_genome.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fst_g$chrom <- factor(fst_g$chrom, levels = chr_ord)
g_fg <- ggplot(fst_g, aes(mid / 1e6, fst, colour = chrom == "chr5")) +
  geom_point(size = 0.6, alpha = 0.8) +
  facet_grid(pair ~ chrom, scales = "free_x", space = "free_x") +
  # a tick every 5 Mb, labelled every 10 Mb (panels are narrow)
  scale_x_continuous(breaks = seq(0, 100, 5), labels = function(b) ifelse(b %% 10 == 0, b, ""), expand = expansion(add = 0.5)) +
  scale_colour_manual(values = c("grey40", "#C8423B"), guide = "none") +
  labs(x = "Position (Mb)", y = sprintf("Hudson Fst (%d-SNP windows)", fw)) +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.spacing = unit(1, "pt"),
        strip.text.x = element_text(size = 6), strip.text.y = element_text(angle = 0, hjust = 0.5, lineheight = 0.85),
        axis.text.x = element_text(size = 5.5))
for (ext in c("png", "svg")) ggsave(file.path(res_dir, paste0("fst_native_pairs_genome.", ext)), g_fg,
                                    width = 17, height = 8.5, units = "cm", dpi = 400, bg = "white", device = if (ext == "svg") svglite::svglite else NULL)
message("chr5_inversion_tests.R completed successfully")
