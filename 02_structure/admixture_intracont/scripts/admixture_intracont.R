# admixture_intracont.R  ADMIXTURE within Australia and within North America: CV curves + K=2..4 barplots
# Run:     OT_AI_SET=<mac2R90|maf5sub> Rscript 02_structure/admixture_intracont/scripts/admixture_intracont.R
# Inputs:  02_structure/admixture_intracont/files/<set>/{aus38,usa103}/admixture.{K}.s{rep}.Q, admixture.nosex, cv_error.csv
#          popmap_demes9.txt (region of each sample), popmap_sites.txt (site),
#          02_structure/intracont_usa/files/summary_Stats_mac1_R95_USA.tsv (site order along the cline, Av. PC1)
# Outputs: 02_structure/admixture_intracont/results/<set>/FigS_admixture_intracont.{pdf,png,svg}
#          02_structure/admixture_intracont/results/<set>/cv_summary.tsv
# (External ADMIXTURE step: see 02_structure/admixture_intracont/scripts/admixture_intracont.sh)
#
# Colours: each cluster takes the colour of the region whose samples carry the most
# ancestry in it on average (one-to-one, greedy on the region x cluster matrix);
# clusters left over when K > number of regions are drawn in greys.

source("project_tools/config.R")

ai_set  <- Sys.getenv("OT_AI_SET", "mac2R90")   # mac2R90 (canonical) | maf5sub (see the .sh header)
dir_in  <- file.path("02_structure/admixture_intracont/files", ai_set)
dir_res <- file.path("02_structure/admixture_intracont/results", ai_set)
dir.create(dir_res, showWarnings = FALSE, recursive = TRUE)
k_bars <- 2:4

demes <- read.csv("00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_demes9.txt",
                  sep = "\t", header = FALSE, col.names = c("id", "deme"))
sites <- read.csv(path_popmap_sites, sep = "\t", header = FALSE, col.names = c("id", "site"))

usa_site_order <-
  read.delim(file.path(dir_intracont_usa, "summary_Stats_mac1_R95_USA.tsv"), check.names = FALSE) %>%
  dplyr::arrange(dplyr::desc(`Av. PC1`)) %>%
  dplyr::pull(Location) %>% gsub("[ ,]+", "_", .)

ranges <- list(
  aus38  = list(label = "Australia", cols = aus_region_cols,
                region = c(Australia_West = "West", Australia_Canberra = "Canberra", Australia_East = "East")),
  usa103 = list(label = "North America", cols = usa_region_cols,
                region = c(USA_Florida = "Florida", USA_east = "East", USA_midWest = "Mid-West")))
greys <- c("grey35", "grey65", "grey85")

# permute the columns of Q to maximise correlation with the reference (previous K)
align_to <- function(Q, ref) {
  if (is.null(ref)) return(Q)
  cmat <- cor(Q, ref); ord <- integer(0); free <- seq_len(ncol(Q))
  for (j in seq_len(ncol(ref))) {
    i <- free[which.max(cmat[free, j])]; ord <- c(ord, i); free <- setdiff(free, i)
  }
  Q[, c(ord, free), drop = FALSE]
}

# one-to-one greedy assignment of clusters to regions by mean ancestry
cluster_cols <- function(Q, region, pal) {
  m <- sapply(seq_len(ncol(Q)), function(j) tapply(Q[, j], region, mean))
  out <- rep(NA_character_, ncol(Q))
  while (any(is.finite(m))) {
    w <- which(m == max(m, na.rm = TRUE), arr.ind = TRUE)[1, ]
    out[w[2]] <- pal[rownames(m)[w[1]]]; m[w[1], ] <- NA; m[, w[2]] <- NA
  }
  out[is.na(out)] <- greys[seq_len(sum(is.na(out)))]
  out
}

cv_all <- list(); bar_all <- list()
for (tag in names(ranges)) {
  r <- ranges[[tag]]; d <- file.path(dir_in, tag)
  ids <- read.table(file.path(d, "admixture.nosex"))[[2]]
  meta <- data.frame(id = ids) %>%
    dplyr::left_join(demes, "id") %>% dplyr::left_join(sites, "id") %>%
    dplyr::mutate(region = unname(r$region[deme]))
  stopifnot(!anyNA(meta$region))
  # Sample order: individual PC1 of the within-range PCA on the same SNP set, descending (left = highest),
  # regions by their mean PC1, descending. Falls back to the site order when that PCA has no per-sample scores.
  pca_rds <- file.path(if (tag == "usa103") dir_intracont_usa else dir_intracont_aus,
                       paste0(if (tag == "usa103") "usa" else "australia",
                              if (ai_set == "mac2R90") "_mac2R90" else "", ".rds"))
  sc <- if (file.exists(pca_rds)) readRDS(pca_rds)$pca_scores else NULL
  if (!is.null(sc)) {
    meta <- dplyr::left_join(meta, sc %>% dplyr::select(id = sampID, PC1), "id")
    stopifnot(!anyNA(meta$PC1))
    meta <- dplyr::mutate(meta, s_rank = -PC1)
    reg_lev <- meta %>% dplyr::group_by(region) %>% dplyr::summarise(m = mean(PC1)) %>%
      dplyr::arrange(dplyr::desc(m)) %>% dplyr::pull(region)
  } else {
    message("No pca_scores in ", pca_rds, ": ordering by site")
    meta <- if (tag == "usa103") {
      dplyr::mutate(meta, s_rank = match(site, usa_site_order),
                    s_rank = ifelse(is.na(s_rank), match(region, c("Florida", "East", "Mid-West")) * 3 + 0.5, s_rank))
    } else dplyr::mutate(meta, s_rank = match(region, c("West", "Canberra", "East")))
    reg_lev <- unname(r$region)
  }
  meta <- dplyr::mutate(meta, region = factor(region, levels = reg_lev))
  ranges[[tag]]$reg_lev <- reg_lev

  cv <- read.csv(file.path(d, "cv_error.csv"))
  cv_all[[tag]] <- dplyr::mutate(cv, range = r$label)

  ref <- NULL
  for (k in k_bars) {
    best <- cv %>% dplyr::filter(k == !!k) %>% dplyr::slice_max(loglik, n = 1, with_ties = FALSE)
    Q <- as.matrix(read.table(file.path(d, sprintf("admixture.%d.s%d.Q", k, best$rep))))
    Q <- align_to(Q, ref); colnames(Q) <- paste0("V", seq_len(k)); ref <- Q
    cols <- cluster_cols(Q, meta$region, r$cols)
    ord <- order(meta$region, meta$s_rank, -Q[, which.max(colMeans(Q))])
    bar_all[[paste(tag, k)]] <- data.frame(meta, Q, check.names = FALSE) %>%
      tidyr::pivot_longer(dplyr::starts_with("V"), names_to = "cluster", values_to = "q") %>%
      dplyr::mutate(fill = cols[as.integer(sub("V", "", cluster))],
                    id = factor(id, levels = meta$id[ord]),
                    k = paste0("K = ", k), range = r$label)
  }
}

cv_df <- dplyr::bind_rows(cv_all)
cv_sum <- cv_df %>% dplyr::group_by(range, k) %>%
  dplyr::summarise(cv_mean = mean(cv), cv_min = min(cv), cv_max = max(cv), .groups = "drop")
write.table(cv_sum, file.path(dir_res, "cv_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cv_sum, n = Inf)

cv_plot <- function(lab) {
  s <- dplyr::filter(cv_sum, range == lab)
  ggplot(s, aes(k, cv_mean)) + theme_bw() +
    geom_point(data = dplyr::filter(cv_df, range == lab), aes(k, cv), col = "grey60",
               position = position_jitter(width = 0.08, height = 0), size = 1) +
    geom_line() + geom_point(size = 2.5) +
    geom_point(data = s[which.min(s$cv_mean), ], col = "red", size = 3.5) +
    scale_x_continuous(breaks = 1:4) +
    labs(x = "K", y = "Cross-validation error", title = lab)
}
bar_plot <- function(lab) {
  dplyr::bind_rows(bar_all) %>% dplyr::filter(range == lab) %>%
    dplyr::mutate(region = factor(region, levels = ranges[[which(sapply(ranges, `[[`, "label") == lab)]]$reg_lev)) %>%
    ggplot(aes(id, q, fill = fill)) + theme_classic() +
    geom_col(col = "gray10", width = 1, lwd = 0.1) +
    scale_fill_identity() +
    ggh4x::facet_nested(k ~ region, scales = "free_x", space = "free_x", switch = "y") +
    labs(x = NULL, y = NULL) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
          strip.text.y = element_text(size = 10), panel.spacing = unit(0.2, "lines"))
}

fig <- patchwork::wrap_plots(cv_plot("Australia"), bar_plot("Australia"),
                             cv_plot("North America"), bar_plot("North America"),
                             ncol = 2, widths = c(1, 3)) +
  patchwork::plot_annotation(tag_levels = "A")
f <- file.path(dir_res, "FigS_admixture_intracont")
for (ext in c("pdf", "png", "svg"))
  ggsave(paste0(f, ".", ext), fig, units = "cm", width = 26, height = 16, dpi = 300)
message("Saved: ", f, ".{pdf,png,svg}")
message("admixture_intracont.R completed successfully")
