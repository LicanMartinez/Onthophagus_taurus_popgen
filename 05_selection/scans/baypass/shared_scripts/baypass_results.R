# baypass_results.R  Drift-aware calibration of the differentiation scan (D10)
# After baypass_run.sh STEP=full and STEP=pod. Per set (demes9 = main, countries5 =
# check):
#   1. Per-SNP table: XtX* and the six C2 contrasts, with their chi2 -log10 p and the
#      POD thresholds (99 % / 99.9 % quantiles of the same statistic on the PODs,
#      simulated under the compartment's Omega). chr5 is reported with the autosomal
#      Omega (canonical: the inversion is part of the signal) and its own Omega.
#   2. Calibration: observed share of SNPs above the POD 99.9 % threshold vs the 0.1 %
#      expected under the neutral covariance model -- per contrast. The Italy~Spain/
#      France control should sit near 1x; the invader contrasts above it.
#   3. PBS peaks (zoom/files/peaks.tsv): max C2 of the lineage contrasts inside each
#      peak, and its p against random intervals of the same width on the same
#      compartment (circular shifts, 2000 draws); number of SNPs above POD 99.9 %.
#   4. Spearman rho between per-SNP PBS (zoom/files/snp_fst_pbs.rds) and C2.
# Outputs: baypass/<set>/files/baypass_snps.tsv.gz, baypass_calibration.tsv,
#          baypass_pbs_peaks.tsv ; baypass/<set>/omega.png, manhattan_c2*.png
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/baypass_results.R

source("05_selection/scans/shared_scripts/scan_config.R")
suppressPackageStartupMessages(library(ggplot2))
set.seed(20261019)
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
RF <- function(set) bp_dir(set, "files")
peaks <- read.delim("05_selection/scans/other_metrics/zz_legacy_v1/zoom/files/peaks.tsv")
snp_pbs <- readRDS("05_selection/scans/other_metrics/zz_legacy_v1/zoom/files/snp_fst_pbs.rds")
lin_ctr <- list(Australia = c("aus_vs_italy", "aus_vs_native"),
                `North America` = c("usa_vs_aus", "usa_vs_native"))
lin_pbs <- c(Australia = "pbs_Australia", `North America` = "pbs_North America")
lp_col <- "log10(1/pval)"

read_run <- function(set, prefix, ctr) {
  O <- file.path(RF(set), "out")
  x <- read.table(file.path(O, paste0(prefix, "_summary_pi_xtx.out")), header = TRUE, check.names = FALSE)
  c2 <- read.table(file.path(O, paste0(prefix, "_summary_contrast.out")), header = TRUE, check.names = FALSE)
  out <- data.frame(idx = x$MRK, M_P = x$M_P, XtXst = x$XtXst, lp_XtX = x[[lp_col]])
  for (k in seq_along(ctr)) {
    d <- c2[c2$CONTRAST == k, ]; d <- d[order(d$MRK), ]
    out[[paste0("C2_", ctr[k])]] <- d$C2; out[[paste0("lp_", ctr[k])]] <- d[[lp_col]]
  }
  out
}
stat_cols <- function(ctr) c("XtXst", paste0("C2_", ctr))
lp_of <- function(st) if (st == "XtXst") "lp_XtX" else sub("^C2_", "lp_", st)   # its chi2 -log10 p

for (set in strsplit(Sys.getenv("OT_BP_SETS", "demes9 countries5"), " ")[[1]]) {
  D <- RF(set)
  if (!file.exists(file.path(D, "out", "pod_auto_summary_contrast.out"))) { message("skip ", set, ": no POD runs"); next }
  ctr <- readLines(file.path(D, "contrasts_names.txt"))
  pops <- readLines(file.path(D, "pops.txt"))
  snps <- read.delim(file.path(D, "snps.tsv"), colClasses = c(CHROM = "character"))

  # --- POD thresholds per Omega -------------------------------------------------------
  pod <- lapply(setNames(c("auto", "chr5", "X"), c("auto", "chr5", "X")), function(cp) read_run(set, paste0("pod_", cp), ctr))
  thr <- lapply(pod, function(p) sapply(stat_cols(ctr), function(s) quantile(p[[s]], c(0.99, 0.999), na.rm = TRUE)))
  # empirical p against the PODs of the same Omega: (1 + #POD >= x) / (M + 1), right tail
  emp_p <- function(x, null) { null <- sort(null[!is.na(null)]); M <- length(null)
    (1 + M - findInterval(x, null, left.open = TRUE)) / (M + 1) }

  # --- observed: auto chunks, chr5 (both Omegas), X ---------------------------------
  obs <- list()
  for (cp in c("auto", "chr5", "X")) {
    s <- snps[snps$comp == cp, ]
    runs <- switch(cp,
      auto = setNames(paste0("full_auto_c", sort(unique(s$chunk))), sort(unique(s$chunk))),
      chr5 = c(omauto = "full_chr5_omauto", omchr5 = "full_chr5_omchr5"),
      X    = c(`1` = "full_X"))
    for (r in names(runs)) {
      v <- read_run(set, runs[[r]], ctr)
      ss <- if (cp == "auto") s[s$chunk == as.integer(r), ] else s
      ss <- ss[match(v$idx, ss$idx), c("CHROM", "POS", "comp")]
      om <- if (cp == "chr5") sub("om", "", r) else cp
      ss$omega <- om
      tt <- thr[[om]]
      for (st in stat_cols(ctr)) {
        ss[[st]] <- v[[st]]
        ss[[lp_of(st)]] <- v[[lp_of(st)]]
        ss[[paste0("pod999_", st)]] <- v[[st]] > tt["99.9%", st]
        ss[[paste0("pod99_", st)]]  <- v[[st]] > tt["99%", st]
        ss[[paste0("pemp_", st)]]   <- emp_p(v[[st]], pod[[om]][[st]])
      }
      ss$M_P <- v$M_P
      obs[[paste(cp, r)]] <- ss
    }
  }
  obs <- do.call(rbind, obs); rownames(obs) <- NULL
  obs <- obs[order(match(obs$CHROM, chrom_levels), obs$POS, obs$omega), ]
  gz <- gzfile(file.path(D, "baypass_snps.tsv.gz"), "w")
  write.table(obs, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)

  # canonical view: chr5 with the autosomal Omega
  can <- obs[!(obs$comp == "chr5" & obs$omega == "chr5"), ]
  # q (BH) of the POD empirical p, over the canonical genome-wide set, per statistic
  for (st in stat_cols(ctr)) can[[paste0("qemp_", st)]] <- p.adjust(can[[paste0("pemp_", st)]], "BH")

  # --- 2. calibration -----------------------------------------------------------------
  cal <- do.call(rbind, lapply(c("auto", "chr5", "X", "all"), function(cp) {
    d <- if (cp == "all") can else can[can$comp == cp, ]
    do.call(rbind, lapply(stat_cols(ctr), function(st) {
      lp <- d[[lp_of(st)]]
      q <- p.adjust(10^-lp, "BY")
      data.frame(set = set, comp = cp, stat = st, n = nrow(d),
                 n_pod999 = sum(d[[paste0("pod999_", st)]], na.rm = TRUE),
                 excess_pod999 = mean(d[[paste0("pod999_", st)]], na.rm = TRUE) / 0.001,
                 n_pod99 = sum(d[[paste0("pod99_", st)]], na.rm = TRUE),
                 excess_pod99 = mean(d[[paste0("pod99_", st)]], na.rm = TRUE) / 0.01,
                 n_BY05 = sum(q < 0.05, na.rm = TRUE),           # analytic chi2 p, BY
                 n_qemp05 = sum(p.adjust(d[[paste0("pemp_", st)]], "BH") < 0.05, na.rm = TRUE),  # POD p, BH
                 n_qemp10 = sum(p.adjust(d[[paste0("pemp_", st)]], "BH") < 0.10, na.rm = TRUE))
    }))
  }))
  write.table(cal, file.path(D, "baypass_calibration.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  print(cal[cal$comp == "all", ], digits = 3, row.names = FALSE)

  # --- 3. PBS peaks ------------------------------------------------------------------
  # null: intervals of the peak's width starting at random SNPs of the same compartment
  # (can is sorted by chromosome then position, so each start's interval is a run of rows)
  null_max <- function(pool, st, w, B = 2000) {
    j <- sample(nrow(pool), B, replace = TRUE)
    vapply(j, function(a) {
      b <- a; while (b < nrow(pool) && pool$CHROM[b + 1] == pool$CHROM[a] && pool$POS[b + 1] <= pool$POS[a] + w) b <- b + 1
      max(pool[[st]][a:b], na.rm = TRUE)
    }, 0)
  }
  pk <- do.call(rbind, lapply(seq_len(nrow(peaks)), function(i) {
    p <- peaks[i, ]
    d <- can[can$CHROM == p$chr, ]
    pool <- can[can$comp == d$comp[1], ]
    inn <- d$POS >= p$start & d$POS <= p$end
    w <- max(p$end - p$start, 1)
    do.call(rbind, lapply(lin_ctr[[p$lineage]], function(cn) {
      st <- paste0("C2_", cn)
      obs_max <- if (any(inn)) max(d[[st]][inn], na.rm = TRUE) else NA
      nul <- null_max(pool, st, w)
      data.frame(p[, c("lineage", "chr", "start", "end", "source", "nn")], contrast = cn,
                 n_snps = sum(inn), max_C2 = obs_max,
                 p_max_vs_random = if (is.na(obs_max)) NA else mean(nul >= obs_max, na.rm = TRUE),
                 n_pod999 = sum(d[[paste0("pod999_", st)]][inn], na.rm = TRUE),
                 n_pod99 = sum(d[[paste0("pod99_", st)]][inn], na.rm = TRUE))
    }))
  }))
  write.table(pk, file.path(D, "baypass_pbs_peaks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  print(pk[, c("lineage", "chr", "start", "contrast", "n_snps", "max_C2", "p_max_vs_random", "n_pod999")],
        digits = 3, row.names = FALSE)

  # --- 4. PBS vs C2 per SNP ------------------------------------------------------------
  m <- merge(can, snp_pbs, by.x = c("CHROM", "POS"), by.y = c("chr", "pos"))
  for (l in names(lin_ctr)) for (cn in lin_ctr[[l]])
    message(sprintf("[%s] rho(%s, C2 %s) = %.2f (n = %d)", set, lin_pbs[[l]], cn,
                    cor(m[[lin_pbs[[l]]]], m[[paste0("C2_", cn)]], method = "spearman", use = "complete"), nrow(m)))

  # --- figures ---------------------------------------------------------------------------
  om <- as.matrix(read.table(file.path(D, "out", "omega_auto_s1_mat_omega.out")))
  dimnames(om) <- list(pops, pops)
  cr <- cov2cor(om)
  o <- intersect(c("Spain", "France", "Italy", "Australia", "Australia_East", "Australia_Canberra",
                   "Australia_West", "USA", "USA_Florida", "USA_east", "USA_midWest"), pops)
  od <- expand.grid(a = o, b = rev(o)); od$r <- cr[cbind(match(od$a, pops), match(od$b, pops))]
  od$om <- om[cbind(match(od$a, pops), match(od$b, pops))]
  g <- ggplot(od, aes(a, b, fill = r)) + geom_tile() +
    geom_text(aes(label = sprintf("%.2f", om)), size = 2.6) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B8423A", limits = c(-1, 1), name = "cor") +
    labs(x = NULL, y = NULL) +   # BayPass Omega, autosomes; fill = correlation, labels = Omega
    theme_minimal(9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(bp_dir(set, "omega.png"), g, width = 6, height = 5, dpi = 200, bg = "white")

  # Manhattan in the style of shared_scripts/plot_manhattans.R: one row per contrast,
  # grey bands by chromosome, red = above the POD 99.9 % threshold of its Omega
  scan_chr <- c(paste0("chr", 1:3), "chr5", "Schr6", "chr7", "chr8", "chr10", "chr11")
  # two figures: the topology-aware pair contrasts, and one population vs all the rest
  # (+ "source": each invader vs its ABC source -- Australia vs Italy, USA vs Australia)
  # y: C2 (red = > POD 99.9 %), -log10 POD empirical p and -log10 q (BH) (red = q < 0.05)
  ylab <- c(c2 = "BayPass C2", p = "-log10 p (POD empirical)", q = "-log10 q (BH)")
  for (yv in names(ylab)) for (fam in c("pairs", "one_vs_all", "source")) {
  cf <- switch(fam, pairs = ctr[!grepl("_vs_all$", ctr)], one_vs_all = ctr[grepl("_vs_all$", ctr)],
               source = c("aus_vs_italy", "usa_vs_aus"))
  mh <- do.call(rbind, lapply(cf, function(cn) {
    st <- paste0("C2_", cn)
    data.frame(group = cn, chr = can$CHROM, position = can$POS,
               value = switch(yv, c2 = can[[st]], p = -log10(can[[paste0("pemp_", st)]]),
                              q = -log10(can[[paste0("qemp_", st)]])),
               sig = if (yv == "c2") can[[paste0("pod999_", st)]] else can[[paste0("qemp_", st)]] < 0.05)
  }))
  message(sprintf("  figure %s/%s: %d points, range %s", yv, fam, nrow(mh), paste(signif(range(mh$value, na.rm = TRUE), 3), collapse = "..")))
  mh$group <- factor(mh$group, levels = cf)
  mh$chr <- factor(mh$chr, levels = intersect(scan_chr, unique(mh$chr)))
  mh$band <- factor(as.integer(mh$chr) %% 2)
  g <- ggplot(mh, aes(position / 1e6, value)) +
    geom_point(aes(colour = band), size = 0.5) +
    geom_point(data = mh[mh$sig, ], colour = "firebrick", size = 0.9) +
    scale_colour_manual(values = c(`0` = "grey55", `1` = "grey25")) +
    facet_grid(group ~ chr, scales = "free_x", space = "free_x") +
    # red = above POD 99.9 % of its compartment's Omega (C2) or q (BH on POD empirical p) < 0.05; X = chr8, own Omega
    labs(x = "Position (Mb)", y = ylab[[yv]]) +
    theme_bw(base_size = 10) +
    theme(panel.spacing.x = unit(0.4, "mm"), axis.text.x = element_text(size = 7),
          strip.text.y = element_text(angle = 0), legend.position = "none")
  ggsave(bp_dir(set, sprintf("manhattan_%s%s.png", c(c2 = "c2", p = "c2_p", q = "c2_q")[[yv]],
                                   if (fam == "pairs") "" else paste0("_", fam))), g,
         width = 9, height = 1.2 + 1 * length(cf), dpi = 200, bg = "white", limitsize = FALSE)
  }
}
message("baypass_results.R completed successfully")
