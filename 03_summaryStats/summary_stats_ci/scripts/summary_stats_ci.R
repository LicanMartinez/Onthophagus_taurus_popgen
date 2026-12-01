# summary_stats_ci.R  Block-bootstrap confidence intervals on diversity stats
# Revision item G1.6 (Molecular Ecology): Reviewer 1 objected that the reduction
# in diversity in the invasive ranges was asserted qualitatively. This attaches
# a percentile CI to each estimate so "lower" becomes a statement with an
# interval behind it.
#
# THE RULE THAT MAKES THIS VALID: the bootstrap must reproduce the estimator it
# brackets. snpR weights each SNP by the number of individuals genotyped there
# ((maj.count + min.count)/2), so the same weights are handed to the resampler,
# and the bootstrap point estimate is checked against snpR's own value.
# Resampling unit is the RAD LOCUS, not the SNP: SNPs within one 400 bp locus
# are in near-complete linkage, so treating them as independent draws would give
# intervals several times too narrow.
#
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf01.rds
#          03_summaryStats/summary_stats_global/files/summstats.rds  (point estimates)
# Outputs: 03_summaryStats/summary_stats_ci/files/diversity_ci.csv
#          03_summaryStats/summary_stats_ci/files/diversity_ci.rds
#
# D6 (2026-10-13): the X is chr8 and males are hemizygous. Rows now carry a
# `compartment` column: "autosomes" = snpR on the object without chr8 (the
# cross-check against snpR runs on that object); "X" = he/pi from the haploid-male
# allele counts written by summary_stats_global.R (x_counts_maf01.rds; blocks =
# 1 kb bins, since those counts carry no RAD locus id; weight = called copies/2)
# and Fis from snpR on the X restricted to females (same ratio bootstrap).

source("project_tools/config.R")

snp_in <- file.path(dir_snpr, "snps_maf01.rds")
if (!file.exists(snp_in)) stop("Missing input: ", snp_in,
  "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R")

# block_bootstrap_ci(), block_bootstrap_ratio_ci() and locus_of(): shared with summary_stats_demes.R
source("03_summaryStats/summary_stats_ci/scripts/bootstrap_ci_helpers.R")

ot_all <- readRDS(snp_in)
is_x <- ot_all@snp.meta$CHROM == x_chrom
ot <- ot_all[which(!is_x), ]   # D6: autosomes; the X is handled below

message("Computing per-SNP statistics (snpR)...")
ot <- calc_he(ot, facets = "Country")
ot <- calc_pi(ot, facets = "Country")
# keep_components retains var_comp_b / var_comp_c / nk, which the Fis bootstrap
# below needs: snpR's weighted_mean_fis is a RATIO of weighted variance
# components, not a weighted mean of the per-SNP fis column (see below).
ot <- calc_fis(ot, facets = "Country", keep_components = TRUE)
# calc_maf is what carries maj.count/min.count: in this snpR version they are
# returned ONLY when "maf" is among the requested stats, not with he/pi/fis. Ask
# for it, or the weights below silently fall back to 1 and the bootstrap ends up
# bracketing the unweighted mean -- which is the failure this module's header
# forbids. (Found 2026-08-22; see CHANGELOG.)
ot <- calc_maf(ot, facets = "Country")

stats_snp <- get.snpR.stats(ot, facets = "Country",
                            stats = c("he", "pi", "fis", "maf"))$single
if (is.null(stats_snp) || !nrow(stats_snp)) stop("snpR returned no per-SNP statistics.")

# Locate the id/weight columns without assuming a fixed snpR schema.
id_col <- intersect(c("ID", "snp_id", ".snp.id"), names(stats_snp))
if (!length(id_col)) {
  id_col <- intersect(c("position", "POS"), names(stats_snp))
  message("NOTE: no SNP ID column found; blocking on ", id_col[1],
          " (CHROM+position), which is coarser than the RAD locus.")
  stats_snp$block <- paste0(stats_snp$CHROM, "_", stats_snp[[id_col[1]]])
} else {
  stats_snp$block <- locus_of(stats_snp[[id_col[1]]])
}

if (!all(c("maj.count", "min.count") %in% names(stats_snp)))
  stop("maj.count/min.count absent from get.snpR.stats() output. Without them the ",
       "bootstrap would weight every SNP equally, while Table 1 reports snpR's ",
       "sample-size-weighted mean -- the interval would bracket a different ",
       "quantity than the estimate it is printed next to. Fix the stats request ",
       "rather than falling back to unweighted.")
stats_snp$w_n <- (stats_snp$maj.count + stats_snp$min.count) / 2

metrics <- intersect(c("he", "pi", "fis"), names(stats_snp))
message("Bootstrapping ", paste(metrics, collapse = ", "), " over ",
        length(unique(stats_snp$block)), " RAD loci x ",
        params$n_boots, " replicates...")

rows <- list()
for (pop in unique(stats_snp$subfacet)) {
  d <- stats_snp[stats_snp$subfacet == pop, ]
  for (mt in metrics) {
    ci <- if (mt == "fis") {
      # weight by nk (total alleles at the SNP), exactly as calc_fis does
      d2 <- d
      d2$den <- d2$var_comp_b + d2$var_comp_c
      block_bootstrap_ratio_ci(d2, num_col = "var_comp_c", den_col = "den",
                               weight_col = "nk", block_col = "block")
    } else {
      block_bootstrap_ci(d, value_col = mt, block_col = "block", weight_col = "w_n")
    }
    rows[[paste(pop, mt)]] <- data.frame(
      population = pop, metric = mt,
      estimate = unname(ci["mean"]), lwr = unname(ci["lwr"]), upr = unname(ci["upr"]),
      n_snps = sum(is.finite(d[[mt]])), n_loci = length(unique(d$block)))
  }
}
ci_tab <- dplyr::bind_rows(rows)
ci_tab$compartment <- "autosomes"

# --- D6: the X ------------------------------------------------------------------
x_in <- file.path(dir_summary_stats, "x_counts_maf01.rds")
if (!file.exists(x_in)) stop("Missing input: ", x_in,
  "\nRun first: Rscript 03_summaryStats/summary_stats_global/scripts/summary_stats_global.R")
xc <- readRDS(x_in)
xc <- xc[xc$n >= 2, ]
xc$pi <- 2 * xc$alt * (xc$n - xc$alt) / (xc$n * (xc$n - 1))
xc$he <- 2 * (xc$alt / xc$n) * (1 - xc$alt / xc$n)
xc$w_n <- xc$n / 2
xc$block <- paste0(xc$CHROM, "_", xc$POS %/% 1000)
x_fem <- calc_fis(ot_all[which(is_x), which(females(ot_all@sample.meta))],
                  facets = "Country", keep_components = TRUE)
fis_x <- get.snpR.stats(x_fem, facets = "Country", stats = "fis")$single
fis_x$block <- locus_of(fis_x[[intersect(c("ID", "snp_id", ".snp.id"), names(fis_x))[1]]])
fis_x$den <- fis_x$var_comp_b + fis_x$var_comp_c
rows_x <- list()
for (pop in unique(xc$pop)) {
  d <- xc[xc$pop == pop, ]
  for (mt in c("he", "pi")) {
    ci <- block_bootstrap_ci(d, value_col = mt, block_col = "block", weight_col = "w_n")
    rows_x[[paste(pop, mt)]] <- data.frame(population = pop, metric = mt,
      estimate = unname(ci["mean"]), lwr = unname(ci["lwr"]), upr = unname(ci["upr"]),
      n_snps = nrow(d), n_loci = length(unique(d$block)))
  }
  d <- fis_x[fis_x$subfacet == pop, ]
  ci <- block_bootstrap_ratio_ci(d, num_col = "var_comp_c", den_col = "den",
                                 weight_col = "nk", block_col = "block")
  rows_x[[paste(pop, "fis")]] <- data.frame(population = pop, metric = "fis",
    estimate = unname(ci["mean"]), lwr = unname(ci["lwr"]), upr = unname(ci["upr"]),
    n_snps = sum(is.finite(d$fis)), n_loci = length(unique(d$block)))
}
ci_x <- dplyr::bind_rows(rows_x)
ci_x$compartment <- "X"

# --- cross-check against snpR's own weighted means ----------------------------
# If these diverge, the interval is bracketing a different quantity than the one
# reported in Table 1 -- which is worse than having no interval at all.
wm <- tryCatch(ot@weighted.means, error = function(e) NULL)
if (!is.null(wm) && nrow(wm)) {
  chk <- wm %>%
    dplyr::filter(!grepl("~", subfacet), facet == "Country") %>%
    dplyr::select(dplyr::any_of(c("subfacet", "weighted_mean_he", "weighted_mean_pi",
                                  "weighted_mean_fis")))
  if (nrow(chk)) {
    message("snpR weighted means for comparison:")
    print(as.data.frame(chk))

    # Enforce the header's rule instead of merely printing it. A silent
    # divergence here is what produced the unweighted CIs of 2026-08-11.
    cmp <- chk %>%
      tidyr::pivot_longer(-subfacet, names_to = "metric", values_to = "snpr") %>%
      dplyr::mutate(metric = sub("^weighted_mean_", "", metric)) %>%
      dplyr::inner_join(ci_tab, by = c("subfacet" = "population", "metric" = "metric")) %>%
      dplyr::mutate(rel = abs(estimate - snpr) / pmax(abs(snpr), 1e-12))
    bad <- cmp %>% dplyr::filter(rel > 0.01)
    if (nrow(bad)) {
      print(as.data.frame(bad %>% dplyr::select(subfacet, metric, snpr, estimate, rel)))
      stop("Bootstrap point estimate does not reproduce snpR's weighted mean for ",
           nrow(bad), " population x metric combination(s) (>1% relative). The CIs ",
           "would bracket a different estimator than Table 1 reports.")
    }
    message("Cross-check passed: bootstrap point estimates reproduce snpR's ",
            "weighted means within 1% for all ", nrow(cmp), " population x metric pairs.")
  }
}

ci_tab <- dplyr::bind_rows(ci_tab, ci_x)
out_csv <- file.path(dir_summary_stats_ci, "diversity_ci.csv")
write.csv(ci_tab, out_csv, row.names = FALSE)
saveRDS(ci_tab, file.path(dir_summary_stats_ci, "diversity_ci.rds"))
message("Saved: ", out_csv)
print(as.data.frame(ci_tab))

message("summary_stats_ci.R completed successfully")
