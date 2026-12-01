# fig_abc.R  ABC (DIYABC-RF) figures and tables for the demography section.
#            Revision items G2.3 (nested model choice) and G2.1 (founding times
#            and bottleneck sizes). Only the canonical rounds R1-R3 are drawn
#            (decision D5 in admin_docs/PLAN.md; R4.x and R5 are exploratory).
#
#   Fig_abc_modelchoice  one row per round: the winning scenario, the forest votes
#                        over all scenarios, and the joint adequacy check (LDA
#                        projection of prior / posterior clouds + observed data)
#   Fig_abc_history      the inferred history as one tree (R3, the joint model):
#                        Spain, France, Italy -> Australia -> North America, with
#                        the estimated times, founder bottlenecks and Ne
#   FigS_abc_posteriors  weighted posterior densities (abcranger .predweights)
#                        against the prior range, every parameter of R1-R3
#   TableS_abc_modelchoice, TableS_abc_estimates
#
# Inputs (no recomputation here):
#   06_simulations/abc/files/abc_estimates_R1R3.csv, abc_modelchoice_R1R3.csv  (abc_estimates.R)
#   06_simulations/abc/files/<R>/lda_<R>[ _tiU_rs_only]_scores.csv              (abc_lda_plot.R)
#   06_simulations/abc/results/<R>/<R>_s<k>.png                                   (abc_plot_scenarios.R)
#   06_simulations/abc/files/<R>/run[/estim]/estim_<p>.predweights             (abcranger, step 2)
# Run from the repo root Onthophagus/:
#   Rscript manuscript/Resubmission/assets/scripts/fig_abc.R

source("manuscript/Resubmission/assets/scripts/_assets_config.R")

est <- read.csv(file.path(dir_abc, "abc_estimates_R1R3.csv"), stringsAsFactors = FALSE)
mc  <- read.csv(file.path(dir_abc, "abc_modelchoice_R1R3.csv"), stringsAsFactors = FALSE)

rounds <- c("R1", "R2", "R3")
round_title <- c(R1 = "R1 — native range", R2 = "R2 — source of Australia",
                 R3 = "R3 — source of North America")
scen_lab <- list(
  R1 = c("(Spa,Fra),Ita", "(Ita,Fra),Spa", "(Ita,Spa),Fra", "Fra = Ita×Spa"),
  R2 = c("Italy", "Spain", "ghost", "Ita+Spa", "Ita+ghost", "Ita+Spa+ghost"),
  R3 = c("Italy", "Spain", "ghost", "Australia", "Ita+Spa", "Ita+ghost", "Spa+ghost",
         "Ita+Spa+ghost"))
# Posterior layer of the LDA check: R3 uses the dump narrowing only tiU and rs,
# the one that confirmed the winner (notes section 6.6.4); narrowing all nine
# identified parameters pushed the observed point to the tail as an artefact.
lda_file <- c(R1 = "lda_R1_scores.csv", R2 = "lda_R2_scores.csv",
              R3 = "lda_R3_tiU_rs_only_scores.csv")
est_dir <- c(R1 = file.path(dir_abc, "R1", "run", "estim"),
             R2 = file.path(dir_abc, "R2", "run"), R3 = file.path(dir_abc, "R3", "run"))

theme_abc <- function(base = 8) theme_bw(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = base, face = "bold"))
col_win <- "#B2182B"; col_lose <- "grey70"

# --- Fig_abc_modelchoice ----------------------------------------------------------
row_panels <- lapply(rounds, function(r) {
  m <- mc[mc$stage == r, ]
  w <- m$scenario[m$winner]
  m$lab <- factor(scen_lab[[r]][m$scenario], levels = scen_lab[[r]])

  tree_png <- file.path(dir_abc_res, r, sprintf("%s_s%d.png", r, w))
  p_tree <- patchwork::wrap_elements(full = grid::rasterGrob(png::readPNG(tree_png),
                                                             interpolate = TRUE))
  # no titles (round names go in the caption); P(winner) and OOB error inside the votes panel
  p_votes <- ggplot(m, aes(lab, votes, fill = winner)) +
    geom_col(width = 0.7) +
    annotate("text", x = Inf, y = 0.97, hjust = 1.05, vjust = 1, size = 2.4, lineheight = 0.9,
             label = sprintf("P(winner) = %.2f\nOOB error = %.2f", m$post_proba[1], m$oob_error[1])) +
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
  p_lda <- ggplot() +
    geom_point(data = pri[!pri$win, ], aes(LD1, LD2), colour = col_lose, size = 0.25, alpha = 0.4) +
    geom_point(data = pri[pri$win, ], aes(LD1, LD2), colour = col_win, size = 0.25, alpha = 0.35) +
    geom_point(data = post, aes(LD1, LD2), colour = "black", size = 0.25, alpha = 0.35) +
    geom_point(data = obs, aes(LD1, LD2), shape = 23, fill = "gold", colour = "black", size = 2.6) +
    # LDA: prior (grey; red = winner), posterior (black), observed (diamond) -- explained in the caption
    theme_abc()
  list(p_tree, p_votes, p_lda)
})
fig_mc <- patchwork::wrap_plots(unlist(row_panels, recursive = FALSE), ncol = 3,
                                widths = c(1, 1, 1.1)) +
  patchwork::plot_annotation(tag_levels = "A")
# Branch version only: the manuscript Figure S3 is drawn by fig_abc_thesis.R.
ggsave(file.path(sub("/files(/|$)", "/results\\1", dir_abc), "Fig_abc_modelchoice.png"), fig_mc, width = 18, height = 19, units = "cm", dpi = 400, bg = "white")

# --- Fig_abc_history --------------------------------------------------------------
# One tree under the joint model of R3 (all five populations), so every number
# comes from one posterior. Unidentified quantities (90% CI wider than 70% of
# the prior) are printed in grey italics: they are drawn because the tree needs
# a value, not because the data fixed it.
g <- function(p) est[est$stage == "R3" & est$param == p, ]
fmt_t <- function(p) { e <- g(p); sprintf("%s = %s gen (%s–%s)", p,
  format(round(e$median), big.mark = ","), format(round(e$q05), big.mark = ","),
  format(round(e$q95), big.mark = ",")) }
fmt_n <- function(e) ifelse(e$median >= 1000, sprintf("%.0fk", e$median / 1000), sprintf("%.0f", e$median))
id <- function(p) g(p)$identified

x <- c(Spain = 1, France = 2, Italy = 3, Australia = 4, `North America` = 5)
t_ <- function(p) g(p)$median
top <- t_("tm2") * 2.2
branch <- data.frame(
  pop = c("Spain", "France", "Italy", "Australia", "Australia", "North America", "North America"),
  y0  = c(1, 1, 1, 1, t_("tbA"), 1, t_("tbU")),
  y1  = c(t_("tm2"), t_("tm1"), top, t_("tbA"), t_("tiA"), t_("tbU"), t_("tiU")),
  Ne  = c(g("N1")$median, g("N2")$median, g("N3")$median, g("N4")$median, g("NbA")$median,
          g("N5")$median, g("NbU")$median),
  kind = c("pop", "pop", "pop", "pop", "bottleneck", "pop", "bottleneck"))
branch$x <- x[branch$pop]
rs <- g("rs")$median
join <- data.frame(
  x0 = c(x["Spain"], x["France"], x["France"], x["Australia"], x["North America"]),
  x1 = c(x["Italy"], x["Italy"], x["Spain"], x["Italy"], x["Australia"]),
  y  = c(t_("tm2"), t_("tm1"), t_("tm1"), t_("tiA"), t_("tiU")),
  lty = c("solid", "solid", "dashed", "solid", "solid"),
  lab = c("", sprintf("%.0f%%", 100 * rs), sprintf("%.0f%%", 100 * (1 - rs)), "", ""))
tlab <- data.frame(
  p = c("tm2", "tm1", "tiA", "tiU"),
  x = c(2, 2.5, 3.5, 4.5) , y = c(t_("tm2"), t_("tm1"), t_("tiA"), t_("tiU")))
tlab$lab <- vapply(tlab$p, fmt_t, ""); tlab$ok <- vapply(tlab$p, id, TRUE)
tci <- do.call(rbind, lapply(tlab$p, function(p) data.frame(p = p, lo = g(p)$q05, hi = g(p)$q95))) |>
  merge(tlab[, c("p", "x", "ok")])
nlab <- data.frame(pop = names(x), x = x,
  e = I(list(g("N1"), g("N2"), g("N3"), g("N4"), g("N5"))))
nlab$lab <- paste0("Ne ", vapply(nlab$e, fmt_n, ""))
nlab$ok <- vapply(nlab$e, function(e) e$identified, TRUE)
blab <- data.frame(x = x[c("Australia", "North America")] + c(-0.12, 0.12),
  hj = c(1, 0),
  y = c(t_("tbA") * 1.25, t_("tbU") * 1.05),
  lab = c(sprintf("founders\nNe %s (%s–%s)", fmt_n(g("NbA")), round(g("NbA")$q05), round(g("NbA")$q95)),
          sprintf("founders\nNe %s (%s–%s)", fmt_n(g("NbU")), round(g("NbU")$q05), round(g("NbU")$q95))))

hist_cols <- c(Spain = unname(global_pca_cols["Spain"]), France = unname(global_pca_cols["France"]),
               Italy = "#C9B400", Australia = unname(global_pca_cols["Australia"]),
               `North America` = unname(global_pca_cols["North America"]))
fig_hist <- ggplot() +
  geom_segment(data = join, aes(x = x0, xend = x1, y = y, yend = y, linetype = lty),
               colour = "grey35", linewidth = 0.5) +
  geom_text(data = join[join$lab != "", ], aes(x = x0 + 0.3 * (x1 - x0), y = y, label = lab),
            vjust = 1.6, size = 2.4, colour = "grey25") +
  geom_segment(data = branch, aes(x = x, xend = x, y = y0, yend = y1, colour = pop,
                                  linewidth = log10(Ne)), lineend = "butt") +
  geom_linerange(data = tci, aes(x = x, ymin = lo, ymax = hi), colour = "grey20",
                 linewidth = 0.35) +
  geom_text(data = tlab, aes(x = x, y = y, label = lab, fontface = ifelse(ok, "plain", "italic"),
                             colour = I(ifelse(ok, "black", "grey55"))),
            hjust = -0.06, vjust = -0.45, size = 2.3) +
  geom_text(data = nlab, aes(x = x, y = 0.75, label = lab,
                             colour = I(ifelse(ok, "black", "grey55")),
                             fontface = ifelse(ok, "plain", "italic")), size = 2.3) +
  geom_text(data = blab, aes(x = x, y = y, label = lab, hjust = hj), size = 2.1, lineheight = 0.9) +
  scale_colour_manual(values = hist_cols, guide = "none") +
  scale_linewidth_continuous(range = c(0.6, 4.5), guide = "none") +
  scale_linetype_identity() +
  scale_x_continuous(breaks = x, labels = names(x), limits = c(0.6, 5.9)) +
  scale_y_log10(breaks = c(1, 10, 100, 1000, 10000), labels = scales::label_comma(),
                limits = c(0.6, top * 1.3)) +
  labs(x = NULL, y = "Generations before sampling (log scale)") +
  theme_abc(9) + theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_blank())
# Standalone history (Figure 2B is drawn by fig_pca_abc.R): branch results only, not an asset.
ggsave(file.path(sub("/files(/|$)", "/results\\1", dir_abc), "Fig_abc_history.png"), fig_hist, width = 17, height = 13, units = "cm", dpi = 400, bg = "white")

# --- FigS_abc_posteriors ----------------------------------------------------------
# abcranger's .predweights holds, for every reference-table record of the chosen
# scenario, the parameter value and its posterior weight: a weighted density of
# those IS the posterior (not a smoothing of the 90% interval).
dens <- do.call(rbind, lapply(rounds, function(r) {
  e <- est[est$stage == r, ]
  do.call(rbind, lapply(seq_len(nrow(e)), function(i) {
    f <- file.path(est_dir[[r]], paste0("estim_", e$param[i], ".predweights"))
    if (!file.exists(f)) return(NULL)
    w <- read.csv(f)
    lg <- e$shape[i] == "LU"
    v <- if (lg) log10(w$value) else w$value
    d <- stats::density(v, weights = w$weight / sum(w$weight),
                        from = if (lg) log10(e$prior_lo[i]) else e$prior_lo[i],
                        to = if (lg) log10(e$prior_hi[i]) else e$prior_hi[i], n = 256)
    data.frame(stage = r, param = e$param[i], x = if (lg) 10^d$x else d$x,
               y = d$y / max(d$y), log = lg, identified = e$identified[i])
  }))
}))
dens$facet <- paste(dens$stage, dens$param)
est$facet <- paste(est$stage, est$param)
fac_levels <- est$facet[order(match(est$stage, rounds), est$param)]
dens$facet <- factor(dens$facet, levels = fac_levels)
est_f <- est; est_f$facet <- factor(est_f$facet, levels = fac_levels)

# Log-uniform parameters are plotted on a log axis: ggh4x lets each facet keep its
# own x scale (log for LU, linear for UN).
x_scales <- lapply(fac_levels, function(f) {
  if (est$shape[est$facet == f] == "LU") scale_x_log10(labels = function(b) ifelse(b >= 1000, paste0(b / 1000, "k"), as.character(b)))
  else scale_x_continuous()
})
names(x_scales) <- fac_levels
# One facet_wrap per round (6 columns: R1 one row, R2 two, R3 three) stacked with patchwork, so every
# round starts on a new row; rounds are separated by more space than rows within a round.
# Strips use the display names (tb -> te, time of expansion).
disp <- function(p) sub("^tb", "te", p)
# v2.6b (Lican 2026-10-24): columns per round so no row has gaps (R1 6, R2 5, R3 7); strips tinted with the light
# colour of the continent each round is about (R1 Europe, R2 Australia, R3 North America; Figure 1 continent colours)
ncol_r <- c(R1 = 6, R2 = 5, R3 = 7)
cont_col <- readRDS(file.path(dir_radpainter, "radpainter.rds"))$ann_colors$Continent
strip_fill <- vapply(c(R1 = "Europe", R2 = "Australia", R3 = "North America"),
                     function(cn) grDevices::colorRampPalette(c(cont_col[[cn]], "white"))(10)[7], "")
post_round <- function(r, legend = FALSE) {
  d <- dens[dens$stage == r, ]; e <- est_f[est_f$stage == r, ]
  lv <- fac_levels[startsWith(fac_levels, paste0(r, " "))]
  d$facet <- factor(d$facet, levels = lv); e$facet <- factor(e$facet, levels = lv)
  lab <- setNames(paste(r, disp(sub("^R[0-9] ", "", lv))), lv)
  ggplot(d, aes(x, y)) +
    geom_area(aes(fill = identified), alpha = 0.6, colour = "grey20", linewidth = 0.25) +
    geom_vline(data = e, aes(xintercept = median), linewidth = 0.3) +
    geom_vline(data = e, aes(xintercept = q05), linewidth = 0.25, linetype = "dashed") +
    geom_vline(data = e, aes(xintercept = q95), linewidth = 0.25, linetype = "dashed") +
    ggh4x::facet_wrap2(~ facet, scales = "free_x", ncol = ncol_r[[r]], labeller = as_labeller(lab),
                       strip = ggh4x::strip_themed(background_x = ggh4x::elem_list_rect(fill = strip_fill[[r]], colour = "grey40"))) +
    ggh4x::facetted_pos_scales(x = x_scales[lv]) +
    scale_fill_manual(values = c(`TRUE` = "#2166AC", `FALSE` = "grey75"), drop = FALSE,
                      labels = c(`TRUE` = "identified", `FALSE` = "not identified"), name = NULL) +
    scale_y_continuous(breaks = NULL) +
    labs(x = NULL, y = NULL) +
    theme_abc(7) + theme(strip.text = element_text(size = 6.5), panel.spacing = unit(2, "mm"),
                         plot.margin = margin(4, 2, 9, 2),
                         legend.position = if (legend) "top" else "none")
}
dens$identified <- factor(dens$identified, levels = c(TRUE, FALSE))
rows <- vapply(rounds, function(r) ceiling(sum(startsWith(fac_levels, paste0(r, " "))) / ncol_r[[r]]), 0)
fig_post <- patchwork::wrap_plots(lapply(seq_along(rounds), function(k) post_round(rounds[k], legend = k == 1)),
                                  ncol = 1, heights = rows) +
  patchwork::plot_annotation(caption = "Parameter value (x-axis spans the prior); y: posterior density (scaled)",
                             theme = theme(plot.caption = element_text(hjust = 0.5, size = 7)))
save_fig(fig_post, "FigureS8_ABC_posteriors", width = 18, height = 4 + 3.1 * sum(rows), out_dir = dir_abc)

# --- tables -----------------------------------------------------------------------
tab_mc <- mc
tab_mc$scenario_label <- unlist(lapply(rounds, function(r) scen_lab[[r]]))[seq_len(nrow(mc))]
save_tab(tab_mc[, c("stage", "scenario", "scenario_label", "votes", "winner", "post_proba", "oob_error")],
         "TableS4_ABC_modelchoice", out_dir = dir_abc)
tab_est <- est; tab_est$param <- disp(tab_est$param)
tab_est <- tab_est[, c("stage", "scenario", "param", "label", "median", "q05", "q95",
                   "shape", "prior_lo", "prior_hi", "rel_width", "identified", "nmae", "cover90")]
save_tab(tab_est, "TableS4_ABC_estimates", out_dir = dir_abc)
