# gone_usa_subsample.R  Sample-size check for the Australian GONE discordance (PLAN D19, 2026-10-28).
#
# USA noX_no5 subsampled to n = 38 (all of Australia) and n = 20 (one Australian deme), 20 replicates each,
# GONE at 2.0 2.5 3.0 3.5 cM/Mb (Mulatona job 300663). If the North American bottleneck survives at n = 38,
# sample size does not explain why pooled Australia shows none.
# Per replicate: depth = Ne before (gm of gen 150-200) / floor (gm of the 3 lowest gen 10-100).
#
# Inputs:  04_demography/gone/files/usa_subsample_noX_no5/Output_Ne_USA_n<N>_r<RR>_cM<X>,
#          files/subpops_noX_no5_dense/Output_Ne_USA_cM<X> (all 103), Output_Ne_Australia_* demes,
#          files/calib_noX_dense/Output_Ne_Australia_cM<X> (pooled Australia, 38; chr5 kept)
# Outputs: results/usa_subsample/gone_usa_subsample.{pdf,png}, files/usa_subsample_noX_no5/depth.tsv
#
#   Rscript 04_demography/gone/scripts/gone_usa_subsample.R

source("project_tools/config.R")
gm <- function(x) exp(mean(log(x)))
G   <- "04_demography/gone/files"
out <- "04_demography/gone/results/usa_subsample"; dir.create(out, FALSE, TRUE)
RATES <- c(2.0, 2.5, 3.0, 3.5)
rd <- function(f, lab, n, rep) {
  x <- read.table(f, skip = 1, header = TRUE)
  data.frame(set = lab, n = n, rep = rep, cMMb = as.numeric(sub(".*_cM", "", basename(f))),
             g = x$Generation, Ne = x$Geometric_mean)
}
sub_ <- do.call(rbind, lapply(list.files(file.path(G, "usa_subsample_noX_no5"), "^Output_Ne_", full.names = TRUE), function(f) {
  b <- basename(f); n <- as.integer(sub(".*_n(\\d+)_r.*", "\\1", b))
  rd(f, sprintf("USA subsample n = %d", n), n, sub(".*_r(\\d+)_.*", "\\1", b))
}))
ref <- function(dir, pat, lab, n) {   # rate suffixes are cM2.0 or cM2.00 depending on the run
  fs <- list.files(file.path(G, dir), sprintf("^Output_Ne_%s_cM[0-9.]+$", pat), full.names = TRUE)
  fs <- fs[round(as.numeric(sub(".*_cM", "", fs)), 2) %in% RATES]
  do.call(rbind, lapply(fs, rd, lab = lab, n = n, rep = "ref"))
}
refs <- rbind(ref("subpops_noX_no5_dense", "USA", "USA all (103)", 103),
              ref("calib_noX_dense", "Australia", "Australia pooled (38)", 38),
              ref("subpops_noX_no5_dense", "Australia_WestCanberra", "Australia West + Canberra (20)", 20))
d <- rbind(sub_, refs); d <- d[d$g >= 10 & d$g <= 200 & d$cMMb %in% RATES, ]

depth <- do.call(rbind, lapply(split(d, list(d$set, d$rep, d$cMMb), drop = TRUE), function(x) {
  data.frame(set = x$set[1], n = x$n[1], rep = x$rep[1], cMMb = x$cMMb[1],
             before = gm(x$Ne[x$g >= 150]), floor = gm(head(sort(x$Ne[x$g <= 100]), 3)),
             g_floor = round(mean(x$g[x$g <= 100][order(x$Ne[x$g <= 100])][1:3])))
}))
depth$depth <- depth$before / depth$floor
write.table(depth, file.path(G, "usa_subsample_noX_no5", "depth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(aggregate(cbind(depth, floor, g_floor) ~ set + cMMb, depth, function(v) signif(median(v), 3)))

lv <- c("USA subsample n = 38", "USA subsample n = 20")
s <- d[d$set %in% lv, ]; s$panel <- factor(s$set, lv)
r <- d[!d$set %in% lv, ]
r <- do.call(rbind, lapply(lv, function(l) transform(r, panel = l))); r$panel <- factor(r$panel, lv)
p1 <- ggplot() +
  geom_line(data = s, aes(g, Ne, group = rep), colour = "grey55", linewidth = 0.3, alpha = 0.7) +
  geom_line(data = r, aes(g, Ne, colour = set), linewidth = 0.9) +
  scale_colour_manual(values = c(`USA all (103)` = "#08519c", `Australia pooled (38)` = "#d95f02",
                                 `Australia West + Canberra (20)` = "#7570b3"), name = NULL) +
  scale_y_log10() + facet_grid(panel ~ cMMb, labeller = labeller(cMMb = function(x) paste(x, "cM/Mb"))) +
  labs(x = "generations before sampling", y = "Ne (diploid)",
       title = "GONE on USA subsampled to Australian sample sizes (grey = 20 replicates each; no chr5 / chr8)",
       subtitle = "Pooled Australia keeps chr5 (calib_noX_dense); West+Canberra drawn in both rows for reference") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
p2 <- ggplot(depth[depth$rep != "ref", ], aes(factor(cMMb), depth, fill = factor(n))) +
  geom_boxplot(outlier.size = 0.6) +
  geom_point(data = depth[depth$rep == "ref", ], aes(factor(cMMb), depth, colour = set), inherit.aes = FALSE, size = 2.5, shape = 18) +
  scale_y_log10() + scale_fill_manual(values = c(`20` = "grey85", `38` = "grey55"), name = "USA subsample n") +
  scale_colour_manual(values = c(`USA all (103)` = "#08519c", `Australia pooled (38)` = "#d95f02",
                                 `Australia West + Canberra (20)` = "#7570b3"), name = NULL) +
  labs(x = "cM/Mb", y = "bottleneck depth\n(Ne gen 150-200 / floor gen 10-100)") + theme_bw(base_size = 9)
p <- patchwork::wrap_plots(p1, p2, ncol = 1, heights = c(2.2, 1))
ggsave(file.path(out, "gone_usa_subsample.pdf"), p, width = 12, height = 10)
ggsave(file.path(out, "gone_usa_subsample.png"), p, width = 12, height = 10, dpi = 200)
