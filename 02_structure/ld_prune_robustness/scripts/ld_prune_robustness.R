# ld_prune_robustness.R  Is the neutral structure robust to LD pruning? (G1.1)
# -----------------------------------------------------------------------------
# Revision item G1.1 (Molecular Ecology, Reviewer 1): the published PCA and
# ADMIXTURE were run on SNPs in linkage -- several SNPs per RAD locus, no LD
# pruning. populations_singleSNP.sh rebuilt the neutral dataset with one SNP
# per locus and pruned it at r^2 = 0.1 / 0.2 / 0.5. This module answers the
# actual question: do the five groups (Spain, France, Italy, Australia, North
# America) still separate, and does the CV-optimal K change?
#
# CRITICAL: the pruned lists index the SINGLE-SNP Stacks run (15,773 SNPs), NOT
# the published maf05_R95 set (43,527). They are different runs of `populations`,
# so the pruned sets are not subsets of the published VCF. The marker IDs are
# therefore verified against this run's own plink .map before subsetting.
#
# Inputs:  00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/populations.snps.vcf
#          00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/populations.plink.map
#          00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP/pruned_r{01,02,05}.prune.in
#          02_structure/ld_prune_robustness/files/admixture/r*/cv_error.csv
#              (bash 02_structure/ld_prune_robustness/scripts/admixture_pruned.sh, WSL)
#          02_structure/pca_global/files/pca.rds   (published PCA, for comparison)
# Outputs: 02_structure/ld_prune_robustness/files/snps_single.rds
#          02_structure/ld_prune_robustness/files/snps_{r01,r02,r05}.rds
#          02_structure/ld_prune_robustness/files/pca_metrics.csv
#          02_structure/ld_prune_robustness/files/cv_error.csv
#          02_structure/ld_prune_robustness/files/ld_prune_summary.csv
#          02_structure/ld_prune_robustness/files/ld_prune.rds
#          02_structure/ld_prune_robustness/results/ld_prune_comparison.png
#          <assets>/FigS_LD_pruning_robustness.{pdf,png}

source("project_tools/config.R")

vcf_single <- file.path(dir_pop_single, "populations.snps.vcf")
map_single <- file.path(dir_pop_single, "populations.plink.map")
if (!file.exists(vcf_single) || !file.exists(map_single)) {
  stop("Missing single-SNP Stacks output in ", dir_pop_single,
       "\nRun first: bash 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations_singleSNP.sh")
}

tags     <- names(params$ld_prune_tags)          # r01 r02 r05
r2_of    <- params$ld_prune_tags
dir_admx <- file.path(dir_ld_prune, "admixture")

# =============================================================================
# 1. Import the single-SNP VCF (cached: it is a 107 MB read)
# =============================================================================

snp_rds <- file.path(dir_ld_prune, "snps_single.rds")
if (file.exists(snp_rds)) {
  message("Reusing cached import: ", snp_rds)
  snps_single <- readRDS(snp_rds)
} else {
  message("Importing ", vcf_single, " ...")
  snps_single <- import_snps(vcf_single)
  saveRDS(snps_single, snp_rds)
  message("Saved: ", snp_rds, "  (", nrow(snps_single@snp.meta), " SNPs, ",
          nrow(snps_single@sample.meta), " samples)")
}

# =============================================================================
# 2. Map the plink marker IDs onto the snpR object, and VERIFY
# =============================================================================
# plink and the VCF are two --outputs of the SAME `populations` call, but snpR's
# read_vcf does NOT preserve the VCF row order (it groups by scaffold), so the
# i-th .map row is NOT the i-th snpR SNP. Markers are therefore matched by their
# Stacks locus identifier: the VCF ID field is "<locus>:<col>:<strand>" and the
# plink marker ID is "<locus>_<col>". The (CHROM, bp) coordinates are then
# checked to agree for every matched marker; anything less would risk silently
# keeping the wrong SNPs.

plink_map <- read.table(map_single, sep = "\t", header = FALSE, comment.char = "#",
                        col.names = c("chrom", "snp_id", "cm", "bp"),
                        stringsAsFactors = FALSE)

snp_meta <- snps_single@snp.meta
pos_col  <- intersect(c("position", "POS", "pos"), names(snp_meta))[1]
if (is.na(pos_col)) stop("Cannot find a position column in snp.meta: ",
                         paste(names(snp_meta), collapse = ", "))

if (nrow(plink_map) != nrow(snp_meta)) {
  stop("plink .map has ", nrow(plink_map), " markers but the VCF import has ",
       nrow(snp_meta), " SNPs -- they are not the same `populations` run.")
}

snp_key <- sub("^([^:]+):([^:]+):.*$", "\\1_\\2", as.character(snp_meta$ID))
if (anyDuplicated(snp_key) || anyDuplicated(plink_map$snp_id)) {
  stop("Duplicated marker identifiers -- cannot match .map to the VCF unambiguously.")
}
m <- match(plink_map$snp_id, snp_key)
if (anyNA(m)) stop(sum(is.na(m)), " plink markers have no matching VCF ID -- ",
                   "the .map and the VCF are not from the same run.")
# import_snps() rewrites '.' -> '_' in CHROM; apply the same to the .map.
map_chrom <- gsub("\\.", "_", plink_map$chrom)
if (!identical(as.character(map_chrom), as.character(snp_meta$CHROM[m])) ||
    !identical(as.integer(plink_map$bp), as.integer(snp_meta[[pos_col]][m]))) {
  stop("Matched markers disagree on CHROM/position -- refusing to subset.")
}
message("Verified: all ", nrow(plink_map), " plink markers matched to the VCF ",
        "by locus ID, with identical CHROM+position.")
# plink marker ID -> row index in the snpR object
map_to_snpr <- setNames(m, plink_map$snp_id)

# =============================================================================
# 3. Subset by each pruned list
# =============================================================================

pruned <- list(); prune_counts <- integer(0)
for (tg in tags) {
  pf <- file.path(dir_pop_single, paste0("pruned_", tg, ".prune.in"))
  if (!file.exists(pf)) stop("Missing prune list: ", pf,
    "\nRun first: bash 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations_singleSNP.sh")
  keep_ids <- readLines(pf)
  idx <- unname(map_to_snpr[keep_ids])
  if (anyNA(idx)) stop("prune.in for ", tg, " contains ", sum(is.na(idx)),
                       " IDs absent from the .map -- wrong dataset.")
  obj <- subset_snpR_data(snps_single, .snps = sort(idx))
  out <- file.path(dir_ld_prune, paste0("snps_", tg, ".rds"))
  saveRDS(obj, out)
  message("Saved: ", out, "  (r2<=", r2_of[[tg]], ": ", length(idx), " SNPs kept of ",
          nrow(plink_map), ")")
  pruned[[tg]]       <- obj
  prune_counts[[tg]] <- length(idx)
}

# =============================================================================
# 4. PCA on each pruned set + the published set, with quantitative separation
# =============================================================================
# Two numbers per dataset, both computed on the PC1-PC2 plane:
#
#   sep_ratio  = (mean distance between the 5 group centroids) /
#                (mean within-group RMS distance to its own centroid).
#                >1 means groups are farther apart than they are wide.
#   knn_purity = fraction of samples whose k nearest neighbours share their
#                group. This is the direct operationalisation of "do the five
#                groups separate": it is 1 when the groups are disjoint clouds
#                and ~0.2 (chance, 5 groups) when they are not.
#
# The pairwise centroid separations are also kept, because a global mean can
# hide one collapsed pair (Spain/France are the ones at risk: n=10 and n=11).

group_of <- function(x) {
  g <- ifelse(x == "USA", "North America", x)
  factor(g, levels = c("Spain", "France", "Italy", "Australia", "North America"))
}

pca_metrics <- function(pca, label) {
  d <- pca$data$pca
  grp <- group_of(d$Country)
  xy  <- as.matrix(d[, c("PC1", "PC2")])

  cent <- do.call(rbind, lapply(levels(grp), function(g) colMeans(xy[grp == g, , drop = FALSE])))
  rownames(cent) <- levels(grp)
  within_rms <- vapply(levels(grp), function(g) {
    m <- xy[grp == g, , drop = FALSE]
    sqrt(mean(rowSums(sweep(m, 2, colMeans(m))^2)))
  }, numeric(1))

  cd <- as.matrix(dist(cent))
  pairs <- t(combn(levels(grp), 2))
  pair_sep <- data.frame(
    dataset = label,
    g1 = pairs[, 1], g2 = pairs[, 2],
    centroid_dist = cd[pairs],
    # scaled by the two groups' own spread -> a unitless separation per pair
    pair_sep_ratio = cd[pairs] / ((within_rms[pairs[, 1]] + within_rms[pairs[, 2]]) / 2),
    stringsAsFactors = FALSE)

  # k-NN group purity
  k <- params$ld_knn
  dm <- as.matrix(dist(xy)); diag(dm) <- Inf
  nn <- t(apply(dm, 1, function(r) order(r)[1:k]))
  purity <- mean(vapply(seq_len(nrow(nn)), function(i) mean(grp[nn[i, ]] == grp[i]), numeric(1)))
  purity_by_g <- tapply(vapply(seq_len(nrow(nn)),
                               function(i) mean(grp[nn[i, ]] == grp[i]), numeric(1)),
                        grp, mean)

  summ <- data.frame(
    dataset       = label,
    pc1_var       = unname(pca$pca_loadings[1]),
    pc2_var       = unname(pca$pca_loadings[2]),
    pc3_var       = unname(pca$pca_loadings[3]),
    sep_ratio     = mean(cd[lower.tri(cd)]) / mean(within_rms),
    min_pair_sep  = min(pair_sep$pair_sep_ratio),
    min_pair      = paste(pair_sep[which.min(pair_sep$pair_sep_ratio), c("g1", "g2")],
                          collapse = "-"),
    knn_purity    = purity,
    stringsAsFactors = FALSE)
  summ <- cbind(summ, as.data.frame(t(purity_by_g)) %>%
                  setNames(paste0("purity_", gsub(" ", "", names(purity_by_g)))))
  list(summary = summ, pairs = pair_sep, plot = global_pca_plot(pca, title = label))
}

pca_res <- list()
for (tg in tags) {
  message("PCA on ", tg, " (r2<=", r2_of[[tg]], ") ...")
  p <- run_global_pca(pruned[[tg]])
  pca_res[[tg]] <- pca_metrics(p, sprintf("pruned r2<=%.1f (%d SNPs)",
                                          r2_of[[tg]], prune_counts[[tg]]))
  pca_res[[tg]]$tag <- tg
}

# Published PCA (module 04) as the reference point.
pub_rds <- file.path(dir_pca_global, "pca.rds")
if (file.exists(pub_rds)) {
  pub <- readRDS(pub_rds)$pca
  pca_res[["published"]] <- pca_metrics(pub, "published maf05 (43,527 SNPs, unpruned)")
  pca_res[["published"]]$tag <- "published"
} else {
  warning("Published PCA not found (", pub_rds, "); comparison omitted. ",
          "Run: Rscript 02_structure/pca_global/scripts/pca_global.R")
}

metrics <- dplyr::bind_rows(lapply(pca_res, `[[`, "summary"))
pair_tab <- dplyr::bind_rows(lapply(pca_res, `[[`, "pairs"))
write.csv(metrics, file.path(dir_ld_prune, "pca_metrics.csv"), row.names = FALSE)
write.csv(pair_tab, file.path(dir_ld_prune, "pca_pairwise_separation.csv"), row.names = FALSE)
message("Saved: ", file.path(dir_ld_prune, "pca_metrics.csv"))

# =============================================================================
# 5. ADMIXTURE cross-validation curves
# =============================================================================

cv_list <- list()
for (tg in tags) {
  f <- file.path(dir_admx, tg, "cv_error.csv")
  if (!file.exists(f)) {
    warning("Missing CV table: ", f, "\nRun first: bash 02_structure/ld_prune_robustness/scripts/admixture_pruned.sh")
    next
  }
  x <- read.csv(f)
  x$dataset <- tg
  x$r2 <- r2_of[[tg]]
  cv_list[[tg]] <- x
}
cv <- if (length(cv_list)) dplyr::bind_rows(cv_list) else NULL

best_k <- NULL
if (!is.null(cv)) {
  write.csv(cv, file.path(dir_ld_prune, "cv_error.csv"), row.names = FALSE)
  message("Saved: ", file.path(dir_ld_prune, "cv_error.csv"))
  best_k <- cv %>%
    dplyr::filter(!is.na(cv_error)) %>%
    dplyr::group_by(dataset, r2) %>%
    dplyr::summarise(best_k = k[which.min(cv_error)],
                     best_cv = min(cv_error), .groups = "drop")
  print(as.data.frame(best_k))
}

# NOTE on the published run: admixture.sh collected log-likelihoods only, and
# the log-likelihood increases monotonically with K (see
# 02_structure/admixture/files/maf5_R95_all192/loglikelihood_table.csv), so the submitted
# analysis never had a CV-based optimal K to compare against. The CV curves here
# are new evidence, not a re-derivation.

# =============================================================================
# 6. Comparative figure + summary table
# =============================================================================

summary_tab <- data.frame(
  dataset = c("published maf05 (unpruned)", "single-SNP (unpruned)",
              paste0("pruned r2<=", unlist(r2_of))),
  r2_threshold = c(NA, NA, unlist(r2_of)),
  n_snps = c(43527L, nrow(plink_map), unname(prune_counts[tags])),
  stringsAsFactors = FALSE)
summary_tab$pct_of_single <- round(100 * summary_tab$n_snps / nrow(plink_map), 1)
summary_tab$pct_of_single[1] <- NA
if (!is.null(best_k)) {
  summary_tab$cv_best_k <- c(NA, NA, best_k$best_k[match(tags, best_k$dataset)])
}
mm <- metrics[match(c("published", tags), vapply(pca_res, `[[`, character(1), "tag")), ]
summary_tab$pc1_var    <- c(mm$pc1_var[1], NA, mm$pc1_var[-1])
summary_tab$pc2_var    <- c(mm$pc2_var[1], NA, mm$pc2_var[-1])
summary_tab$sep_ratio  <- c(mm$sep_ratio[1], NA, mm$sep_ratio[-1])
summary_tab$knn_purity <- c(mm$knn_purity[1], NA, mm$knn_purity[-1])

write.csv(summary_tab, file.path(dir_ld_prune, "ld_prune_summary.csv"), row.names = FALSE)
message("Saved: ", file.path(dir_ld_prune, "ld_prune_summary.csv"))

pca_panels <- lapply(c("published", tags), function(tg) {
  if (is.null(pca_res[[tg]])) return(NULL)
  pca_res[[tg]]$plot + theme(plot.title = element_text(size = 8))
})
pca_panels <- Filter(Negate(is.null), pca_panels)

cv_plot <- NULL
if (!is.null(cv)) {
  cv_plot <-
    cv %>%
    dplyr::mutate(set = factor(paste0("r2<=", r2))) %>%
    ggplot(aes(k, cv_error, colour = set, shape = set)) +
    geom_line() + geom_point(size = 2) +
    scale_x_continuous(breaks = 1:9) +
    theme_bw() +
    labs(x = "K", y = "ADMIXTURE CV error", colour = NULL, shape = NULL,
         title = "Cross-validation error across the LD-pruning grid") +
    theme(legend.position = "top", plot.title = element_text(size = 8))
}

pca_grid <- ggpubr::ggarrange(plotlist = pca_panels, ncol = 2, nrow = 2,
                              common.legend = TRUE, legend = "top")
fig <- if (is.null(cv_plot)) pca_grid else
  ggpubr::ggarrange(pca_grid, cv_plot, ncol = 1, heights = c(2.2, 1))

ggsave(file.path(dir_ld_prune_res, "ld_prune_comparison.png"), fig,
       width = 18, height = 24, units = "cm", dpi = 300)
message("Saved: ", file.path(dir_ld_prune_res, "ld_prune_comparison.png"))
ggsave(file.path(dir_ld_prune_res, "FigS_LD_pruning_robustness.pdf"), fig,
       width = 18, height = 24, units = "cm")
ggsave(file.path(dir_ld_prune_res, "FigS_LD_pruning_robustness.png"), fig,
       width = 18, height = 24, units = "cm", dpi = 300, bg = "white")
ggsave(file.path(dir_ld_prune_res, "FigS_LD_pruning_robustness.svg"), fig,
       width = 18, height = 24, units = "cm", bg = "white", device = svglite::svglite)
message("Saved: ", file.path(dir_ld_prune_res, "FigS_LD_pruning_robustness.pdf"))

out <- file.path(dir_ld_prune, "ld_prune.rds")
saveRDS(list(summary = summary_tab, metrics = metrics, pairs = pair_tab,
             cv = cv, best_k = best_k, counts = prune_counts,
             n_single = nrow(plink_map), params = params$ld_prune_tags), out)
message("Saved: ", out)

message("ld_prune_robustness.R completed successfully")
