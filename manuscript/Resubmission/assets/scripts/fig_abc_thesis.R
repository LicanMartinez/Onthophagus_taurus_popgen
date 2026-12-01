# fig_abc_thesis.R  Thesis version of Fig_abc_modelchoice (cap. 1, Fig. 1.5).
#            Same three rows and the same data as fig_abc.R, restyled for print
#            at page width:
#   - one title per row, on the tree only ("R2 — source of Australia"); the
#     scenario number, parameter list and winner box are dropped from the tree
#     (abc_plot_scenarios.R, ABC_CLEAN_WINNERS=1 -> <R>_s<k>_clean.png)
#   - no title on the votes panel (the red bar already shows the winner); the
#     OOB error goes inside the panel as text
#   - no title on the LDA panel (explained in the caption)
#   - larger base font and point sizes
# Inputs: as fig_abc.R, plus 06_simulations/abc/results/<R>/<R>_s<k>_clean.png
# Outputs: 06_simulations/abc/results/Fig_abc_modelchoice_thesis.{png,pdf}
# Run from the repo root Onthophagus/:
#   ABC_CLEAN_WINNERS=1 Rscript 06_simulations/abc/scripts/abc_plot_scenarios.R
#   Rscript manuscript/Resubmission/assets/scripts/fig_abc_thesis.R

source("manuscript/Resubmission/assets/scripts/_assets_config.R")

mc <- read.csv(file.path(dir_abc, "abc_modelchoice_R1R3.csv"), stringsAsFactors = FALSE)

rounds <- c("R1", "R2", "R3")
round_title <- c(R1 = "R1 — native range", R2 = "R2 — source of Australia",
                 R3 = "R3 — source of N. America")
scen_lab <- list(
  R1 = c("(Spa,Fra),Ita", "(Ita,Fra),Spa", "(Ita,Spa),Fra", "Fra = Ita×Spa"),
  R2 = c("Italy", "Spain", "ghost", "Ita+Spa", "Ita+ghost", "Ita+Spa+ghost"),
  R3 = c("Italy", "Spain", "ghost", "Australia", "Ita+Spa", "Ita+ghost", "Spa+ghost",
         "Ita+Spa+ghost"))
lda_file <- c(R1 = "lda_R1_scores.csv", R2 = "lda_R2_scores.csv",
              R3 = "lda_R3_tiU_rs_only_scores.csv")

theme_abc <- function(base = 11) theme_bw(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = base + 1, face = "bold"))
col_win <- "#B2182B"; col_lose <- "grey70"

row_panels <- lapply(rounds, function(r) {
  m <- mc[mc$stage == r, ]
  w <- m$scenario[m$winner]
  m$lab <- factor(scen_lab[[r]][m$scenario], levels = scen_lab[[r]])

  tree_png <- file.path(dir_abc_res, r, sprintf("%s_s%d_clean.png", r, w))
  p_tree <- patchwork::wrap_elements(full = grid::rasterGrob(png::readPNG(tree_png),
                                                             interpolate = TRUE))   # round names in the caption

  p_votes <- ggplot(m, aes(lab, votes, fill = winner)) +
    geom_col(width = 0.7) +
    annotate("text", x = Inf, y = 0.97, hjust = 1.05, vjust = 1, size = 3.6,
             label = sprintf("OOB error = %.2f", m$oob_error[1])) +
    scale_fill_manual(values = c(`TRUE` = col_win, `FALSE` = col_lose), guide = "none") +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = "Forest votes") +
    theme_abc() + theme(axis.text.x = element_text(angle = 40, hjust = 1))

  sc <- read.csv(file.path(dir_abc, r, lda_file[[r]]), stringsAsFactors = FALSE)
  set.seed(1)
  pri <- sc[sc$layer == "prior", ]
  pri <- do.call(rbind, lapply(split(pri, pri$scenario), function(d) d[sample(nrow(d), min(800, nrow(d))), ]))
  pri$win <- pri$scenario == paste0("S", w)
  post <- sc[sc$layer == "posterior", ]
  post <- post[sample(nrow(post), min(800, nrow(post))), ]
  obs <- sc[sc$layer == "observed", ]
  p_lda <- patchwork::free(type = "label", side = "b", ggplot() +
    geom_point(data = pri[!pri$win, ], aes(LD1, LD2), colour = col_lose, size = 0.5, alpha = 0.4) +
    geom_point(data = pri[pri$win, ], aes(LD1, LD2), colour = col_win, size = 0.5, alpha = 0.35) +
    geom_point(data = post, aes(LD1, LD2), colour = "black", size = 0.5, alpha = 0.35) +
    geom_point(data = obs, aes(LD1, LD2), shape = 23, fill = "gold", colour = "black", size = 3.6) +
    theme_abc())   # free(): the LD1 title sits under its own axis, not aligned with the rotated vote labels
  list(p_tree, p_votes, p_lda)
})
fig_mc <- patchwork::wrap_plots(unlist(row_panels, recursive = FALSE), ncol = 3,
                                widths = c(1.05, 1, 1)) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
# manuscript Figure S3 (v2.6): this thesis version is the asset
save_fig(fig_mc, "FigureS3_ABC_modelchoice", width = 18, height = 21, out_dir = dir_abc)
ggsave(file.path(dir_abc_res, "Fig_abc_modelchoice_thesis.png"), fig_mc,
       width = 18, height = 21, units = "cm", dpi = 400, bg = "white")
ggsave(file.path(dir_abc_res, "Fig_abc_modelchoice_thesis.pdf"), fig_mc,
       width = 18, height = 21, units = "cm", device = cairo_pdf)
# --- Fig_abc_history (thesis Fig. 1.4) ---------------------------------------------
# Tree drawn by abc_history_plot() (_abc_history.R), shared with fig_pca_abc.R panel B.
source("manuscript/Resubmission/assets/scripts/_abc_history.R")
fig_hist <- abc_history_plot(11)
ggsave(file.path(dir_abc_res, "Fig_abc_history_thesis.png"), fig_hist,
       width = 17, height = 13, units = "cm", dpi = 400, bg = "white")
ggsave(file.path(dir_abc_res, "Fig_abc_history_thesis.pdf"), fig_hist,
       width = 17, height = 13, units = "cm", device = cairo_pdf)
message("fig_abc_thesis.R completed successfully")
