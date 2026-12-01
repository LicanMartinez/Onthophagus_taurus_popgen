# figS_admixture_K.R  Supplementary ADMIXTURE figure (v2.10; merges the old K-barplot S1 and CV S2, Lican 2026-10-26).
# Left: ancestry proportions for K = 1-9 on the canonical set (params$admix_canon), one row per K. Individuals ordered
# hierarchically (continent, then region/deme; within a region in the Figure 1 tree order), with the region blocks
# (coloured, abbreviated) and the continent bands (light fill, name in the continent colour) underneath, no track titles.
# Right: cross-validation error of the maf5 sets (unpruned; one SNP per locus pruned at r2 0.1 / 0.2 / 0.5), rotated so
# that K runs down the y axis aligned with the barplot rows; solid = canonical set; labels under the panel.
# Clusters are coloured along the sample order (viridis, as Figure 1).
# Inputs:  02_structure/ld_prune_robustness/files/admixture/<tag>/{admixture_pruned.{K}.Q, .nosex, cv_error.csv}
#          02_structure/admixture/files/maf5_R95_all192/log<K>.out (unpruned CV)
#          02_structure/radpainter/files/{radpainter.rds, tip_order_fig1.txt}
# Outputs: manuscript/Resubmission/assets/figures/FigureS1_ADMIXTURE.{png,svg,pdf}
#   Rscript manuscript/Resubmission/assets/scripts/figS_admixture_K.R

source("manuscript/Resubmission/assets/scripts/_assets_config.R")
library(patchwork)

rp <- readRDS(file.path(dir_radpainter, "radpainter.rds"))
tips <- readLines(file.path(dir_radpainter, "tip_order_fig1.txt"))   # Figure 1 order, top to bottom
ann <- rp$annotation[tips, ]
reg_ord <- c("Spain", "France", "Italy", "Australia_West", "Australia_Canberra", "Australia_East",
             "USA_Florida", "USA_east", "USA_midWest")
reg_lab <- c(Spain = "SP", France = "FR", Italy = "IT", Australia_West = "WST", Australia_Canberra = "CNB",
             Australia_East = "EST", USA_Florida = "FL", USA_east = "East coast", USA_midWest = "Midwest")
stopifnot(all(as.character(ann$Region) %in% reg_ord))
ord <- tips[order(match(as.character(ann$Region), reg_ord), seq_along(tips))]   # stable: tree order within region
ann <- rp$annotation[ord, ]; ann$x <- seq_along(ord)

adir <- file.path(dir_ld_prune, "admixture", params$admix_canon)
ids <- read.table(file.path(adir, "admixture_pruned.nosex"))[[2]]
q <- do.call(rbind, lapply(1:9, function(K) {
  m <- read.table(file.path(adir, sprintf("admixture_pruned.%d.Q", K))); colnames(m) <- paste0("C", 1:K)
  m$id <- ids; d <- tidyr::pivot_longer(m, -id, names_to = "cluster", values_to = "value")
  d$x <- match(d$id, ord)
  o <- d %>% dplyr::group_by(cluster) %>% dplyr::summarise(p = weighted.mean(x, value, na.rm = TRUE)) %>% dplyr::arrange(p)
  d$col <- if (K == 1) 1 else (K + 1 - match(d$cluster, o$cluster)) / K   # natives yellow, as Figure 1
  d$K <- K; d }))
q <- q[!is.na(q$x), ]
n <- length(ord)
gap <- 0.12   # vertical gap between K rows, in K units (shared by both panels so the rows align)
q <- q %>% dplyr::group_by(K, x) %>% dplyr::arrange(cluster, .by_group = TRUE) %>%
  dplyr::mutate(ymax = K - 0.5 + gap / 2 + (1 - gap) * cumsum(value), ymin = ymax - (1 - gap) * value) %>% dplyr::ungroup()
# rows top to bottom K = 1..9: y is reversed in both panels
p_bars <- ggplot(q) +
  geom_rect(aes(xmin = x - 0.5, xmax = x + 0.5, ymin = ymin, ymax = ymax, fill = col)) +
  annotate("rect", xmin = 0.5, xmax = n + 0.5, ymin = 1:9 - 0.5 + gap / 2, ymax = 1:9 + 0.5 - gap / 2,
           fill = NA, colour = "grey20", linewidth = 0.25) +
  scale_fill_viridis_c(option = "D", guide = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_reverse(breaks = 1:9, labels = paste0("K = ", 1:9), expand = c(0, 0)) +
  coord_cartesian(ylim = c(9.5, 0.5), clip = "off") +
  labs(x = NULL, y = NULL) + theme_void(8) +
  theme(axis.text.y = element_text(size = 7, hjust = 1, margin = margin(r = 2)))

# region blocks (white separators) and continent bands
blk <- function(v) { r <- rle(as.character(v)); e <- cumsum(r$lengths)
  data.frame(grp = r$values, xmin = e - r$lengths + 0.5, xmax = e + 0.5) }
rb <- blk(ann$Region); cb <- blk(ann$Continent)
ccol <- rp$ann_colors$Continent; rcol <- rp$ann_colors$Region
light <- function(h, a = 0.25) grDevices::adjustcolor(colorspace::lighten(h, 0.8))
dark <- function(h) colorspace::darken(h, 0.35)
txt_col <- function(h) ifelse(colorspace::contrast_ratio(h, "black") > 7, "black", "white")
p_lab <- ggplot() +
  geom_rect(data = cb, aes(xmin = xmin, xmax = xmax, ymin = 0.95, ymax = 1.75), fill = light(ccol[cb$grp]), colour = "white", linewidth = 0.8) +
  geom_text(data = cb, aes(x = (xmin + xmax) / 2, y = 1.35, label = grp), colour = dark(ccol[cb$grp]), size = 2.7, fontface = "bold") +
  geom_rect(data = rb, aes(xmin = xmin, xmax = xmax, ymin = 0.1, ymax = 0.85), fill = rcol[rb$grp], colour = "white", linewidth = 0.6) +
  geom_text(data = rb, aes(x = (xmin + xmax) / 2, y = 0.475, label = reg_lab[grp]), colour = txt_col(rcol[rb$grp]), size = 2.2) +
  scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) + scale_y_reverse(limits = c(1.8, 0), expand = c(0, 0)) +
  theme_void(8)

# CV panel (maf5 sets), rotated
read_log <- function(set) do.call(rbind, lapply(1:9, function(K) {
  ln <- grep("^CV error", readLines(file.path(dir_admix_set(set), paste0("log", K, ".out"))), value = TRUE)
  data.frame(k = K, cv_error = as.numeric(sub(".*: ", "", ln))) }))
read_pruned <- function(tag) read.csv(file.path(dir_ld_prune, "admixture", tag, "cv_error.csv"))
sets <- list(maf5 = list(lab = "all SNPs", d = function() read_log("maf5")),
             r05  = list(lab = "r² ≤ 0.5", d = function() read_pruned("r05")),
             r02  = list(lab = "r² ≤ 0.2", d = function() read_pruned("r02")),
             r01  = list(lab = "r² ≤ 0.1", d = function() read_pruned("r01")))
cv <- do.call(rbind, lapply(names(sets), function(s) { d <- sets[[s]]$d(); d$set <- s; d$lab <- sets[[s]]$lab; d }))
cv <- cv[!is.na(cv$cv_error) & cv$k %in% 1:9, ]
cv$canon <- cv$set == params$admix_canon
stopifnot(any(cv$canon))
cv <- cv[order(cv$set, cv$k), ]
mins <- do.call(rbind, lapply(split(cv, cv$set), function(d) d[which.min(d$cv_error), ]))
ends <- do.call(rbind, lapply(split(cv, cv$set), function(d) d[d$k == 9, ]))
ends <- ends[order(ends$cv_error), ]   # labels spread evenly across the panel width, in the order of their line ends
xr <- range(cv$cv_error); ends$lx <- xr[1] + diff(xr) * seq(0.15, 0.9, length.out = nrow(ends))
p_cv <- ggplot(cv, aes(cv_error, k, group = set)) +
  geom_path(aes(linetype = canon, colour = canon, linewidth = canon)) +
  geom_point(aes(colour = canon), size = 0.7) +
  geom_point(data = mins, aes(colour = canon), shape = 21, size = 2.2, stroke = 0.5, fill = NA) +
  geom_segment(data = ends, aes(x = cv_error, xend = lx, y = 9, yend = 9.75, colour = canon), linewidth = 0.2) +
  geom_text(data = ends, aes(x = lx, y = 9.8, label = lab, colour = canon), angle = 90, hjust = 1, size = 2.1) +  scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "11"), guide = "none") +
  scale_linewidth_manual(values = c(`TRUE` = 0.7, `FALSE` = 0.4), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey40"), guide = "none") +
  scale_y_reverse(breaks = 1:9, expand = c(0, 0)) +
  scale_x_continuous(n.breaks = 3, position = "top") +
  coord_cartesian(ylim = c(9.5, 0.5), clip = "off") +
  labs(x = "CV error", y = NULL) + theme_bw(7) +
  theme(panel.grid.minor = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "none", plot.margin = margin(0, 2, 0, 4))

fig <- (p_bars + p_cv + p_lab + plot_spacer()) +
  plot_layout(ncol = 2, widths = c(5, 1), heights = c(9, 1.15))
save_fig(fig, "FigureS1_ADMIXTURE", width = 18, height = 15, dpi = 400, out_dir = dir_ld_prune)
print(mins[, c("lab", "k", "cv_error")], row.names = FALSE)

# --- comparison of the pruned sets (not a manuscript asset): K = 2-6, one column per set, for choosing the canonical one
read_set <- function(tag, Ks) { a <- file.path(dir_ld_prune, "admixture", tag)
  if (!file.exists(file.path(a, "admixture_pruned.nosex"))) return(NULL)
  ii <- read.table(file.path(a, "admixture_pruned.nosex"))[[2]]
  do.call(rbind, lapply(Ks, function(K) { f <- file.path(a, sprintf("admixture_pruned.%d.Q", K)); if (!file.exists(f)) return(NULL)
    m <- read.table(f); colnames(m) <- paste0("C", 1:K); m$id <- ii
    d <- tidyr::pivot_longer(m, -id, names_to = "cluster", values_to = "value"); d$x <- match(d$id, tips)
    o <- d %>% dplyr::group_by(cluster) %>% dplyr::summarise(p = weighted.mean(x, value, na.rm = TRUE)) %>% dplyr::arrange(p)
    d$col <- match(d$cluster, o$cluster) / K; d$K <- paste0("K = ", K); d$set <- tag; d })) }
cmp <- do.call(rbind, lapply(c("r02", "maf1_r02", "mac2_r02"), read_set, Ks = 2:6))
cmp <- cmp[!is.na(cmp$x), ]
cmp$set <- factor(cmp$set, levels = c("r02", "maf1_r02", "mac2_r02"),
                  labels = c("maf5 1 SNP/locus r² 0.2", "maf1 r² 0.2", "mac2 r² 0.2"))
g_cmp <- ggplot(cmp, aes(x, value, fill = col, group = cluster)) + geom_col(width = 1) +
  facet_grid(K ~ set, switch = "y") + scale_fill_viridis_c(option = "D", guide = "none") +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0), breaks = NULL) + labs(x = NULL, y = NULL) +
  theme_bw(8) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
                      strip.background = element_blank(), strip.text.y.left = element_text(angle = 0))
ggsave(file.path(sub("/files(/|$)", "/results\\1", dir_ld_prune), "admixture_pruned_sets_comparison.png"), g_cmp,
       width = 26, height = 14, units = "cm", dpi = 300, bg = "white")
message("figS_admixture_K.R completed successfully")
