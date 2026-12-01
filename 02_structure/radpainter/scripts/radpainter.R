# radpainter.R  fineRADstructure coancestry heatmap + MCMC dendrogram
# Inputs:  02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.out
#          02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmc.xml
#          02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmcTree.xml
#          resources/fineRADstructure/FinestructureLibrary.R
#          config: points_subr
# Outputs: <assets>/ancestry_heatmap_dendro_maf05_R95_no-inv-logit.{pdf,svg}
#          02_structure/radpainter/files/radpainter.rds  (read by fig_ancestry_heatmap.R)
# (External RADpainter step: see 02_structure/radpainter/scripts/radpainter.sh)

source("project_tools/config.R")

for (f in c(path_rp_chunkfile, path_rp_mcmc, path_rp_tree, path_finestructure_lib)) {
  if (!file.exists(f)) stop("Missing input: ", f,
    "\nRun first: bash 02_structure/radpainter/scripts/radpainter.sh")
}

chunkfile <- path_rp_chunkfile
mcmcfile  <- path_rp_mcmc
treefile  <- path_rp_tree
maxIndv <- 10000
maxPop  <- 10000

source(path_finestructure_lib, chdir = TRUE)

dataraw <- as.matrix(read.table(chunkfile, row.names = 1, header = TRUE, skip = 1))
mcmcxml  <- xmlTreeParse(mcmcfile)
mcmcdata <- as.data.frame.myres(mcmcxml)
treexml  <- xmlTreeParse(treefile)
ttree    <- extractTree(treexml)
tdend    <- myapetodend(ttree, factor = 1)

mapstate      <- extractValue(treexml, "Pop")
mapstatelist  <- popAsList(mapstate)
popnames      <- lapply(mapstatelist, NameSummary)
popnamesplot  <- lapply(mapstatelist, NameMoreSummary)
names(popnames) <- popnamesplot
names(popnamesplot) <- popnamesplot
popdend      <- makemydend(tdend, mapstatelist)
popdend      <- fixMidpointMembers(popdend)
popdendclear <- makemydend(tdend, mapstatelist, "NameMoreSummary")
popdendclear <- fixMidpointMembers(popdendclear)

fullorder <- labels(tdend)
colnames(dataraw) <- gsub("X", "", colnames(dataraw))
datamatrix <- dataraw[fullorder, fullorder]
tmpmat <- datamatrix
tmpmat[tmpmat > maxIndv] <- maxIndv

ann.df <-
  points_subr %>% as.data.frame() %>%
  dplyr::select(Continent, Country, Region = Name) %>%
  dplyr::mutate(Region = ifelse(Region %in% c("Italy_North", "Italy_South"), "Italy", Region)) %>%
  dplyr::mutate(Region = factor(Region, levels = c("Spain", "France", "Italy",
                                                   "Australia_East", "Australia_Canberra", "Australia_West",
                                                   "USA_midWest", "USA_east", "USA_Florida"))) %>%
  as.data.frame() %>% `rownames<-`(points_subr$id)

tmpmat2 <- tmpmat
tmpmat2[tmpmat2 == 0] <- NA
tmpmat4 <- scale(tmpmat2)

ann_colors <- list(
  Continent = c("#FFB90F", "#9400D3", "#00CD00") %>%
    `names<-`(c("Europe", "Australia", "North America")),
  `Region` = c("#FF4040", "#FF7F00", "#FFFF00",
               "#E066FF", "#C71585", "#68228B",
               "#7FFF00", "#32CD32", "darkgreen") %>%
    `names<-`(ann.df$Region %>% levels()))

ph <-
  pheatmap(tmpmat4,
           color = viridis::viridis(100, option = "B", direction = -1),
           cluster_rows = as.hclust(ttree %>% ladderize(right = FALSE)),
           cluster_cols = as.hclust(ttree %>% ladderize(right = FALSE)), treeheight_col = 0,
           annotation_row = ann.df[rownames(tmpmat), c(3, 1)],
           annotation_colors = ann_colors,
           show_colnames = FALSE, fontsize_row = 2.5, treeheight_row = 0,
           annotation_names_row = TRUE, silent = TRUE, show_rownames = FALSE)

ttree.p <- ttree %>% fortify() %>% dplyr::left_join(ann.df %>% dplyr::mutate(label = rownames(.)))
ttree.p$label[!ttree.p$isTip & ttree.p$label <= 0.6] <- NA
ttree.p$label[!ttree.p$isTip] <- round(as.numeric(ttree.p$label[!ttree.p$isTip]), 2)

tp <-
  ttree.p %>%
  ggtree(ladderize = TRUE, right = FALSE) +
  scale_y_reverse() +
  geom_tree(aes()) +
  geom_nodepoint(data = ttree.p[!ttree.p$isTip &
                                  as.numeric(ttree.p$label) > 0.5 &
                                  as.numeric(ttree.p$label) < 1, ],
                 aes(fill = as.numeric(label)), pch = 21, fill = "orange", size = 2) +
  geom_nodepoint(data = ttree.p[!ttree.p$isTip & as.numeric(ttree.p$label) == 1, ],
                 aes(fill = as.numeric(label)), pch = 21, fill = "red", size = 2) +
  scale_color_viridis_d(option = "H", direction = -1, na.value = "grey20") +
  theme(legend.position = "none", plot.margin = unit(c(-0.6, 0, 0.95, 0), units = "cm"))

heatmap_plot <- ggpubr::ggarrange(tp, ph$gtable, widths = c(0.8, 8), heights = c(1, 0.9))

ggsave(file.path(dir_radpainter_res, "ancestry_heatmap_dendro_maf05_R95_no-inv-logit.pdf"), plot = heatmap_plot,
       device = "pdf", units = "cm", height = 19, width = 27)
ggsave(file.path(dir_radpainter_res, "ancestry_heatmap_dendro_maf05_R95_no-inv-logit.svg"), plot = heatmap_plot,
       device = "svg", units = "cm", height = 19, width = 27)
message("Saved: ", file.path(dir_radpainter_res, "ancestry_heatmap_dendro_maf05_R95_no-inv-logit.pdf"))
# --- persist the heatmap ingredients for the paper renderer ------------------
# fig_ancestry_heatmap.R rebuilds Fig 2 from this without re-reading the
# RADpainter XML or sourcing FinestructureLibrary.R.
out <- file.path(dir_radpainter, "radpainter.rds")
saveRDS(list(coancestry_scaled = tmpmat4,   # column-scaled chunk counts, tree order
             tree        = ttree,           # MCMC tree (phylo), node labels = support
             tree_df     = ttree.p,         # fortified tree + sample annotation
             annotation  = ann.df,          # per-sample Continent / Country / Region
             ann_colors  = ann_colors),
        out)
message("Saved: ", out)
message("radpainter.R completed successfully")
