# chr5_karyotype_tracks.R  Per-individual karyotype along chr5 (local "ancestry" of
# the three putative inversion arrangements A, B, C from chr5_local_pca.R).
# No phasing needed: each arrangement has its own ALT-allele frequency per SNP
# (estimated from the homokaryotype panels A/A, B/B, C/C), and an unphased dosage
# d in {0,1,2} has likelihood P(d | k1/k2) = convolution of Bernoulli(p_k1) and
# Bernoulli(p_k2). Summed over SNP windows -> best of the 6 karyotypes per window
# per individual, with posterior support (flat prior). Outside the inversion the
# arrangements share frequencies and support collapses towards 1/6.
# Leave-one-out: a reference individual is scored with its own alleles removed
# from its panel's frequencies.
#
# Inputs:  dir_pop_maf05/populations.snps.vcf (chr5) ;
#          02_structure/chr5_inversion/{files,results}/{karyotypes,local_pc1}.tsv
# Outputs: 02_structure/chr5_inversion/{files,results}/
#          karyotype_tracks.png, window_calls.tsv,
#          diagnostic_snps.tsv, discordant_windows.tsv ;
#          accessory/{diagnostic_snp_genotypes,karyotype_freq_along_chr5}.png

source("project_tools/config.R")
files_dir <- "02_structure/chr5_inversion/files"   # tables
res_dir <- "02_structure/chr5_inversion/results"   # figures
for (d in c(files_dir, res_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
lpca_dir <- files_dir
chr <- "chr5"; win_snps <- 50; diag_dp <- 0.8; eps <- 0.01
karyos <- c("A/A", "A/B", "B/B", "A/C", "B/C", "C/C")
pal <- c("A/A" = "#E9C23F", "A/B" = "#5AAE61", "B/B" = "#3567B0",
         "A/C" = "#E8862A", "B/C" = "#8E5CB5", "C/C" = "#C8423B")
countries <- c("Spain", "France", "Italy", "Australia", "USA")

# --- genotypes (same parsing as chr5_local_pca.R) ------------------------------
l <- readLines(file.path(dir_pop_maf05, "populations.snps.vcf"))
hdr <- strsplit(grep("^#CHROM", l, value = TRUE), "\t", fixed = TRUE)[[1]]
l <- l[!startsWith(l, "#")]; l <- l[sub("\t.*", "", l) == chr]
f <- strsplit(l, "\t", fixed = TRUE); rm(l)
pos <- as.integer(vapply(f, `[`, "", 2))
gt <- do.call(rbind, lapply(f, function(x) substr(x[10:length(x)], 1, 3))); rm(f)
g <- matrix(NA_real_, nrow(gt), ncol(gt))
g[gt == "0/0"] <- 0; g[gt == "0/1" | gt == "1/0"] <- 1; g[gt == "1/1"] <- 2
samples <- hdr[10:length(hdr)]; colnames(g) <- samples
o <- order(pos); pos <- pos[o]; g <- g[o, , drop = FALSE]; rm(gt)
message(sprintf("%s: %d SNPs, %d samples", chr, nrow(g), ncol(g)))

meta <- read.table(file.path(lpca_dir, "karyotypes.tsv"), sep = "\t", header = TRUE)
meta <- meta[match(samples, meta$sample), ]
stopifnot(identical(meta$sample, samples))

# --- arrangement frequencies per SNP ---------------------------------------------
panel <- c(A = "A/A", B = "B/B", C = "C/C")
S <- sapply(panel, function(k) rowSums(g[, meta$karyo == k, drop = FALSE], na.rm = TRUE))
N <- sapply(panel, function(k) 2 * rowSums(!is.na(g[, meta$karyo == k, drop = FALSE])))
p_all <- S / N
clamp <- function(p) pmin(pmax(ifelse(is.na(p), 0.5, p), eps), 1 - eps)

# --- diagnostic SNPs ---------------------------------------------------------------
pairs <- list(AB = c("A", "B"), AC = c("A", "C"), BC = c("B", "C"))
dp <- sapply(pairs, function(pr) abs(p_all[, pr[1]] - p_all[, pr[2]]))
dp[is.na(dp)] <- 0
diag_tab <- data.frame(pos = pos, round(p_all, 3), round(dp, 3))
names(diag_tab) <- c("pos", "pA", "pB", "pC", "dAB", "dAC", "dBC")
diag_tab <- diag_tab[apply(dp, 1, max) >= diag_dp, ]
write.table(diag_tab, file.path(files_dir, "diagnostic_snps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("Diagnostic SNPs (|dp| >= ", diag_dp, "), inside / outside 2-12 Mb:")
for (pr in names(pairs)) {
  d <- pos[which(dp[, pr] >= diag_dp)]
  message(sprintf("  %s: %d / %d", pr, sum(d >= 2e6 & d <= 12e6), sum(d < 2e6 | d > 12e6)))
}

# --- window likelihoods ------------------------------------------------------------
starts <- seq(1, nrow(g) - win_snps + 1, by = win_snps / 2)
win <- data.frame(w = seq_along(starts), start = pos[starts], end = pos[starts + win_snps - 1])
win$mid <- (win$start + win$end) / 2
comb <- do.call(rbind, strsplit(karyos, "/", fixed = TRUE))

calls <- do.call(rbind, lapply(seq_along(samples), function(j) {
  d <- g[, j]; own <- names(panel)[match(meta$karyo[j], panel)]
  p <- p_all
  if (!is.na(own)) {  # leave-one-out for reference individuals
    p[, own] <- ifelse(is.na(d), p_all[, own], (S[, own] - d) / (N[, own] - 2))
  }
  p <- clamp(p)
  ll <- sapply(seq_len(nrow(comb)), function(k) {
    p1 <- p[, comb[k, 1]]; p2 <- p[, comb[k, 2]]
    pr <- cbind((1 - p1) * (1 - p2), p1 * (1 - p2) + p2 * (1 - p1), p1 * p2)
    v <- log(pr[cbind(seq_along(d), ifelse(is.na(d), 1, d + 1))]); v[is.na(d)] <- 0; v
  })
  cs <- rbind(0, apply(ll, 2, cumsum))
  wl <- cs[starts + win_snps, , drop = FALSE] - cs[starts, , drop = FALSE]
  post <- exp(wl - apply(wl, 1, max)); post <- post / rowSums(post)
  b <- max.col(post, ties.method = "first")
  co <- cumsum(c(0, !is.na(d)))
  data.frame(sample = samples[j], w = win$w, call = karyos[b],
             support = post[cbind(seq_along(b), b)],
             n_obs = co[starts + win_snps] - co[starts])
}))
calls <- merge(calls, win, by = "w")
calls <- merge(calls, meta[, c("sample", "Country", "karyo", "PC1", "PC2")], by = "sample")
names(calls)[names(calls) == "karyo"] <- "global"
write.table(calls[order(calls$sample, calls$w), ], file.path(files_dir, "window_calls.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- sanity checks -----------------------------------------------------------------
inb <- calls$mid >= 2e6 & calls$mid <= 12e6
message(sprintf("Inside 2-12 Mb: %.1f%% of window calls match the global karyotype; %.1f%% have support >= 0.9",
                100 * mean(calls$call[inb] == calls$global[inb]), 100 * mean(calls$support[inb] >= 0.9)))
message(sprintf("Outside 2-12 Mb: %.1f%% have support >= 0.9", 100 * mean(calls$support[!inb] >= 0.9)))
print(with(calls[inb, ], round(prop.table(table(global, call), 1), 2)))
disc <- calls[inb & calls$call != calls$global & calls$support >= 0.9, ] %>%
  dplyr::count(sample, Country, global, call, name = "n_windows") %>% dplyr::arrange(-n_windows)
message("Confident (>= 0.9) block windows that disagree with the global karyotype:")
print(as.data.frame(head(disc, 30)))
write.table(disc, file.path(files_dir, "discordant_windows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- plot 1: karyotype tracks ---------------------------------------------------------
ord <- meta %>% dplyr::mutate(k = factor(karyo, levels = karyos)) %>%
  dplyr::arrange(factor(Country, levels = countries), k, PC1)
calls$sample <- factor(calls$sample, levels = rev(ord$sample))
calls$Country <- factor(calls$Country, levels = countries)
calls$call <- factor(calls$call, levels = karyos)
# rank within population so free_y facets have no gaps
calls <- calls %>% dplyr::group_by(Country) %>%
  dplyr::mutate(row = as.integer(droplevels(sample))) %>% dplyr::ungroup()
# tiles meet halfway between consecutive window midpoints (no gaps)
brk <- c(win$start[1], (head(win$mid, -1) + tail(win$mid, -1)) / 2, tail(win$end, 1))
calls$x0 <- brk[calls$w] / 1e6; calls$x1 <- brk[calls$w + 1] / 1e6
lp <- read.table(file.path(lpca_dir, "local_pc1.tsv"), sep = "\t", header = TRUE)
xr <- range(pos) / 1e6

g_track <- ggplot(lp, aes(mid / 1e6, r_block)) +
  geom_line(linewidth = 0.3) + geom_point(size = 0.5) +
  coord_cartesian(xlim = xr, ylim = c(0, 1), expand = FALSE) +
  labs(x = NULL, y = "|cor| local PC1") + theme_bw(base_size = 8) +
  theme(axis.text.x = element_blank(), plot.margin = margin(4, 4, 0, 4))
g_tiles <- ggplot(calls) +
  geom_rect(aes(xmin = x0, xmax = x1, ymin = row - 0.5, ymax = row + 0.5,
                fill = call, alpha = support)) +
  # no lines at 2/12 Mb: that is only the block-PCA window, not a breakpoint

  facet_grid(Country ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = pal, drop = FALSE, name = "Local karyotype") +
  scale_alpha_continuous(range = c(0.08, 1), limits = c(1 / 6, 1), name = "Support") +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  coord_cartesian(xlim = xr, expand = FALSE) +
  labs(x = "chr5 position (Mb)", y = "Individuals (ordered by global karyotype, PC1)") +
  theme_bw(base_size = 8) + theme(strip.text.y = element_text(angle = 0), strip.background = element_rect(fill = NA, colour = "grey40"),
                                  panel.spacing = unit(1, "pt"), plot.margin = margin(0, 4, 4, 4))
gg <- patchwork::wrap_plots(g_track, g_tiles, ncol = 1, heights = c(1, 7), guides = "collect")
for (ext in c("png", "svg")) ggsave(file.path(res_dir, paste0("karyotype_tracks.", ext)), gg,
                                    width = 15, height = 16.5, units = "cm", dpi = 300, bg = "white", device = if (ext == "svg") svglite::svglite else NULL)

# --- accessory plots (accessory/) ----------------------------------------------------
acc_dir <- file.path(res_dir, "accessory"); dir.create(acc_dir, showWarnings = FALSE)
# raw diagnostic SNP genotypes (no smoothing)
raw <- do.call(rbind, lapply(c("AB", "AC"), function(pr) {
  a <- pairs[[pr]][1]; b <- pairs[[pr]][2]
  i <- which(dp[, pr] >= diag_dp); if (!length(i)) return(NULL)
  flip <- p_all[i, b] < p_all[i, a]  # polarize: dosage counts the non-A allele
  d <- g[i, , drop = FALSE]; d[flip, ] <- 2 - d[flip, ]
  data.frame(pair = paste(a, "vs", b), snp = rep(seq_along(i), ncol(d)),
             sample = rep(samples, each = length(i)), geno = c(d))
}))
raw$sample <- factor(raw$sample, levels = rev(ord$sample))
raw$Country <- factor(meta$Country[match(raw$sample, meta$sample)], levels = countries)
raw$geno <- factor(ifelse(is.na(raw$geno), "missing",
                          c("hom A", "het", "hom other")[raw$geno + 1]),
                   levels = c("hom A", "het", "hom other", "missing"))
g_raw <- ggplot(raw, aes(snp, sample, fill = geno)) + geom_tile() +
  facet_grid(Country ~ pair, scales = "free", space = "free") +
  scale_fill_manual(values = c("hom A" = "#E9C23F", "het" = "#B9B9B9",
                               "hom other" = "#3567B0", "missing" = "white"), name = "Genotype") +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) + scale_y_discrete(breaks = NULL) +
  labs(x = sprintf("Diagnostic SNPs (|dp| >= %.1f), in physical order", diag_dp), y = "Individuals") +
  theme_bw(base_size = 8) + theme(strip.text.y = element_text(angle = 0), strip.background = element_rect(fill = NA, colour = "grey40"), panel.spacing = unit(1, "pt"))
for (ext in "png") ggsave(file.path(acc_dir, paste0("diagnostic_snp_genotypes.", ext)), g_raw,
                                    width = 22, height = 20, units = "cm", dpi = 300)
# karyotype frequencies along chr5 per population
fr <- calls %>% dplyr::filter(support >= 0.9) %>% dplyr::count(Country, w, mid, call) %>%
  dplyr::group_by(Country, w) %>% dplyr::mutate(freq = n / sum(n), ymax = cumsum(freq), ymin = ymax - freq) %>%
  dplyr::ungroup()
g_fr <- ggplot(fr, aes(mid / 1e6, freq, fill = call)) +
  geom_rect(aes(xmin = brk[w] / 1e6, xmax = brk[w + 1] / 1e6, ymin = ymin, ymax = ymax)) +
  geom_vline(xintercept = c(2, 12), linetype = "dashed", linewidth = 0.3) +
  facet_grid(Country ~ .) + scale_fill_manual(values = pal, drop = FALSE, name = "Local karyotype") +
  coord_cartesian(xlim = xr, expand = FALSE) +
  labs(x = "chr5 position (Mb)", y = "Karyotype frequency (windows with support >= 0.9)") +
  theme_bw(base_size = 8) + theme(strip.text.y = element_text(angle = 0))
for (ext in "png") ggsave(file.path(acc_dir, paste0("karyotype_freq_along_chr5.", ext)), g_fr,
                                    width = 20, height = 14, units = "cm", dpi = 300)
message("chr5_karyotype_tracks.R completed successfully")
