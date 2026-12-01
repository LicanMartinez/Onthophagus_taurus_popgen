# radpainter_thesis.R  Thesis variant of the co-ancestry figure (Fig. 1.2, cap. 1)
# Same matrix and MCMC tree as radpainter.R (read from its radpainter.rds, no
# recomputation), rebuilt fully in ggplot + patchwork so that an ADMIXTURE
# sidebar can sit between the tree and the region strips (as in the B. terrestris
# coancestry figure, Bombus_popgen/2_BterrestrisAnalysis/02_structure/scripts/
# coancestry_radpainter.R). ADMIXTURE clusters use viridis option D.
# Inputs:  02_structure/radpainter/files/radpainter.rds
#          02_structure/admixture/files/maf5_R95_all192/admixture.<K>.Q (+ its .nosex)
# Outputs: 02_structure/radpainter/results/fig_ancestry_admix_K<K>_thesis.{png,pdf}
# Env:     OT_THESIS_K  (default "3,6": one figure per K; K=6 main, K=3 supplementary)

source("project_tools/config.R")
library(patchwork)

rp  <- readRDS(file.path(dir_radpainter, "radpainter.rds"))
# v2.6 (Lican 2026-10-23): the raw RADpainter estimator (chunk counts each recipient, in rows, receives from each
# donor), not the column-scaled matrix of radpainter.R; zeros (the diagonal) are left blank.
raw <- as.matrix(read.table(path_rp_chunkfile, row.names = 1, header = TRUE, skip = 1))
colnames(raw) <- gsub("X", "", colnames(raw)); raw[raw == 0] <- NA
mat <- raw[rownames(rp$coancestry_scaled), colnames(rp$coancestry_scaled)]
ann <- rp$annotation

# --- tree and tip order (bottom -> top, as ggtree draws it) -------------------
tree <- ape::ladderize(rp$tree, right = FALSE)
tp   <- ggtree::ggtree(tree, linewidth = 0.35)
# v2.6b (Lican 2026-10-24): two node flips so the most similar samples sit next to each other across clades:
# the France + Spain node (France below, next to Italy) and the node joining the two Italian clusters (the cluster
# closer to France / Spain on top, the one closer to the invaders below). Flipped on the drawn tree (ggtree ladderizes
# again, so ape::rotate would be undone); the order is written to files/tip_order_fig1.txt for Figure S1.
reg  <- setNames(as.character(rp$annotation$Region), rownames(rp$annotation))
fs_node <- ape::getMRCA(tree, names(reg)[reg %in% c("France", "Spain")])
it_node <- ape::getMRCA(tree, names(reg)[reg == "Italy"])
stopifnot(all(reg[ape::extract.clade(tree, it_node)$tip.label] == "Italy"),
          all(reg[ape::extract.clade(tree, fs_node)$tip.label] %in% c("France", "Spain")))
tp   <- ggtree::rotate(tp, fs_node)
tp   <- ggtree::rotate(tp, it_node)
# third flip (Lican 2026-10-24): inside the Italian cluster now on top, put its sub-clade sharing most chunks with
# France on top (next to France)
kids <- function(nd) tp$data$node[tp$data$parent == nd & tp$data$node != nd]
tips_of <- function(nd) ape::extract.clade(tree, nd)$tip.label
mean_y <- function(nd) mean(tp$data$y[match(tips_of(nd), tp$data$label)])
fr <- names(reg)[reg == "France"]
it_up <- kids(it_node)[which.min(sapply(kids(it_node), mean_y))]   # reversed y: smaller y = higher on the page
k2 <- kids(it_up)
share_fr <- sapply(k2, function(nd) mean(raw[tips_of(nd), fr], na.rm = TRUE))
if (mean_y(k2[which.max(share_fr)]) > mean_y(k2[which.min(share_fr)])) tp <- ggtree::rotate(tp, it_up)
td   <- tp$data
supp <- suppressWarnings(as.numeric(td$label))
tips <- td %>% dplyr::filter(isTip) %>% dplyr::arrange(y) %>% dplyr::pull(label)
n    <- length(tips)
stopifnot(setequal(tips, rownames(mat)))
writeLines(tips, file.path(dir_radpainter, "tip_order_fig1.txt"))   # top to bottom as drawn (reversed y scale)

# Reversed y so the ladderized tree puts Europe on top, as in the submitted figure;
# the discrete panels then use tips in reverse level order to match.
y_scale <- scale_y_reverse(limits = c(n + 0.5, 0.5), expand = c(0, 0))
blank <- theme(axis.text = element_blank(), axis.title = element_blank(),
               axis.ticks = element_blank(), axis.line = element_blank(),
               panel.border = element_blank(), panel.background = element_blank(),
               panel.grid = element_blank(), plot.margin = margin(0, 0, 0, 0))

tree_p <- tp +
  geom_point(data = td[!td$isTip & !is.na(supp) & supp > 0.5 & supp < 1, ],
             pch = 21, fill = "orange", size = 1.6, stroke = 0.3) +
  geom_point(data = td[!td$isTip & !is.na(supp) & supp == 1, ],
             pch = 21, fill = "red", size = 1.6, stroke = 0.3) +
  y_scale + blank

# --- region / continent strips -----------------------------------------------
strip_df <- ann[tips, ] %>%
  dplyr::mutate(id = factor(tips, levels = rev(tips))) %>%
  tidyr::pivot_longer(c(Continent, Region), names_to = "track", values_to = "grp") %>%
  dplyr::mutate(track = factor(track, levels = c("Continent", "Region")))
# native regions first, then Australia, then North America (legend filled row by row: one continent per row)
region_order <- c("Spain", "France", "Italy", "Australia_West", "Australia_Canberra", "Australia_East",
                  "USA_Florida", "USA_east", "USA_midWest")
region_labs <- c(Spain = "Spain", France = "France", Italy = "Italy",
                 Australia_East = "East", Australia_Canberra = "Canberra",
                 Australia_West = "West", USA_midWest = "Midwest",
                 USA_east = "Atlantic coast", USA_Florida = "Florida")

strip_p <- ggplot() +
  geom_tile(data = strip_df %>% dplyr::filter(track == "Continent"),
            aes(track, id, fill = grp)) +
  scale_fill_manual(values = rp$ann_colors$Continent, name = "Continent",
                    breaks = c("Europe", "Australia", "North America"),
                    guide = guide_legend(order = 1, ncol = 1)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = strip_df %>% dplyr::filter(track == "Region"),
            aes(track, id, fill = grp)) +
  scale_fill_manual(values = rp$ann_colors$Region, labels = region_labs, name = "Region", breaks = region_order,
                    guide = guide_legend(order = 2, ncol = 3, byrow = TRUE)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  blank

# --- heatmap -----------------------------------------------------------------
hm_df <- as.data.frame(as.table(mat[tips, tips]))
names(hm_df) <- c("row", "col", "value")
hm_df <- hm_df %>% dplyr::mutate(row = factor(row, levels = rev(tips)),
                                 col = factor(col, levels = tips))
hm_p <- ggplot(hm_df, aes(col, row, fill = value)) +
  geom_raster() +
  scale_fill_viridis_c(option = "B", direction = -1, na.value = "grey85",
                       name = "Shared chunks",
                       guide = guide_colorbar(order = 3, barwidth = unit(35, "mm"),
                                              barheight = unit(3, "mm"),
                                              title.position = "top")) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  blank

# --- ADMIXTURE sidebar + assembly, one figure per K ---------------------------
# Q matrices from the neutral maf5 set (the one the PCA and the CV-error curve use);
# sample order from that run's own .nosex.
# OT_THESIS_ADMIX = "r02" uses the LD-pruned set (one SNP per locus, r2 <= 0.2; ld_prune_robustness),
# the set of the manuscript (v2.5); default "maf5" keeps the thesis figure on the unpruned Q.
admix_set <- Sys.getenv("OT_THESIS_ADMIX", "maf5")   # the manuscript uses params$admix_canon (mac2_r02)
admix_dir <- if (admix_set == "maf5") file.path(dir_admixture, "maf5_R95_all192") else file.path(dir_ld_prune, "admixture", admix_set)
admix_pre <- if (admix_set == "maf5") "admixture" else "admixture_pruned"
out_sfx   <- if (admix_set == "maf5") "" else paste0("_", admix_set)
samples <- read.csv(file.path(admix_dir, paste0(admix_pre, ".nosex")), sep = "\t", header = FALSE)[[2]]
Ks <- as.integer(strsplit(Sys.getenv("OT_THESIS_K", "3,6"), ",")[[1]])

for (K in Ks) {
  q <- read.csv(file.path(admix_dir, paste0(admix_pre, ".", K, ".Q")),
                sep = " ", header = FALSE)
  colnames(q) <- paste0("C", 1:K)
  q$id <- samples
  stopifnot(all(tips %in% q$id))
  # Order clusters by the mean tip position of the samples they dominate, so the
  # viridis ramp runs along the tree (top cluster = one end of the palette).
  cl_order <- q %>% dplyr::filter(id %in% tips) %>%
    tidyr::pivot_longer(-id, names_to = "cluster") %>%
    dplyr::mutate(y = match(id, tips)) %>%
    dplyr::group_by(cluster) %>%
    dplyr::summarise(y = weighted.mean(y, value)) %>%
    dplyr::arrange(-y) %>% dplyr::pull(cluster)
  adm_p <- q %>% dplyr::filter(id %in% tips) %>%
    tidyr::pivot_longer(-id, names_to = "cluster") %>%
    dplyr::mutate(id = factor(id, levels = rev(tips)), cluster = factor(cluster, levels = cl_order)) %>%
    ggplot(aes(value, id, fill = cluster)) +
    geom_col(width = 1, show.legend = FALSE) +
    scale_fill_viridis_d(option = "D") +
    scale_x_continuous(expand = c(0, 0), breaks = NULL) +
    scale_y_discrete(expand = c(0, 0)) +
    blank

  # square cells: every panel gets the same fixed height H and the heat map a width of H (aspect.ratio alone breaks the row alignment)
  H <- 13.6
  fig <- tree_p + adm_p + strip_p + hm_p +
    plot_layout(widths = unit(c(1.5, 0.95, 0.5, H), "cm"), heights = unit(H, "cm"), guides = "collect") &
    theme(legend.position = "top", legend.title = element_text(size = 10, face = "bold"),
          legend.text = element_text(size = 9), legend.key.size = unit(4, "mm"))

  for (ext in c("png", "pdf", "svg"))
    ggsave(file.path(dir_radpainter_res, paste0("fig_ancestry_admix_K", K, out_sfx, "_thesis.", ext)),
           fig, width = 18, height = 17.2, units = "cm", dpi = 400, bg = "white",
           device = if (ext == "svg") svglite::svglite else NULL)
  message("Saved K = ", K)
}
message("radpainter_thesis.R completed successfully")
