# _abc_history.R  Reusable ABC invasion-history tree (Fig. 2B; thesis Fig. 1.4).
# abc_history_plot() returns the ggplot drawn as panel B of fig_pca_abc.R and by fig_abc_thesis.R.
# Tree of the joint R3 model (scenario 4), read from abc_estimates_R1R3.csv:
#   - branch widths = log10 Ne rescaled to 0.6-4.5, with a black halo so pale Italy reads on white;
#   - above tm2 (Spain-Italy) one grey ancestral branch (size N3: "tm2 merge 1 3");
#   - France is fed at tm1 by two horizontal bands, Spain (1 - rs) and Italy (rs), whose thickness is
#     proportional to the admixture proportion, labelled with the proportion and its 90% interval;
#   - event times sit in the left margin ("9,546 gen\n(5,536-16,157)"), joined to their event by a
#     dashed grey line; Ne of each sampled branch at the bottom, founder Ne at the upper corner of the
#     founder segment; quantities ABC does not identify in grey italics.
# Needs dir_abc and global_pca_cols (source _assets_config.R first).
# Input: 06_simulations/abc/files/abc_estimates_R1R3.csv

abc_history_plot <- function(base = 11, txt = 1, mm_per_x = 14) {
  # mm_per_x: panel width in mm per x unit (one population), used to stop the admixture bands at the flank of the
  # Spain and Italy branches (branch linewidths are in mm, x in data units)
  est <- read.csv(file.path(dir_abc, "abc_estimates_R1R3.csv"), stringsAsFactors = FALSE)
  g <- function(p) est[est$stage == "R3" & est$param == p, ]
  t_ <- function(p) g(p)$median
  id <- function(p) g(p)$identified
  big <- function(v) format(round(v), big.mark = ",", trim = TRUE)
  kf <- function(v) ifelse(v >= 10000, sprintf("%.0fk", v / 1000), ifelse(v >= 1000, sprintf("%.1fk", v / 1000), big(v)))
  ne_lab <- function(p) { e <- g(p); sprintf("Ne %s\n(%s–%s)", kf(e$median), kf(e$q05), kf(e$q95)) }
  est_lab <- function(p, unit = "") { e <- g(p)
    sprintf("%s%s\n(%s–%s)", big(e$median), unit, big(e$q05), big(e$q95)) }

  x <- c(Spain = 1, France = 2, Italy = 3, Australia = 4, `North America` = 5)
  top <- t_("tm2") * 2.6
  rs <- g("rs")
  branch <- data.frame(
    pop = c("Spain", "France", "Italy", "Australia", "Australia", "North America", "North America", "ancestral"),
    x   = c(x[c("Spain", "France", "Italy", "Australia", "Australia", "North America", "North America")], x[["France"]]),
    y0  = c(1, 1, 1, 1, t_("tbA"), 1, t_("tbU"), t_("tm2")),
    y1  = c(t_("tm2"), t_("tm1"), t_("tm2"), t_("tbA"), t_("tiA"), t_("tbU"), t_("tiU"), top),
    Ne  = c(g("N1")$median, g("N2")$median, g("N3")$median, g("N4")$median, g("NbA")$median,
            g("N5")$median, g("NbU")$median, g("N3")$median))
  branch$lw <- scales::rescale(log10(branch$Ne), to = c(0.6, 4.5))
  hist_cols <- c(setNames(unname(global_pca_cols), names(global_pca_cols)), ancestral = "grey70")

  # thin connectors: Spain-Italy at tm2 (with the ancestral branch), the two introductions
  join <- data.frame(x0 = c(x[["Spain"]], x[["Italy"]], x[["North America"]]),
                     x1 = c(x[["Italy"]], x[["Australia"]], x[["Australia"]]),
                     y  = c(t_("tm2"), t_("tiA"), t_("tiU")))
  # admixture bands into France at tm1: thickness (in log10 units) proportional to the proportion
  band_h <- 0.16
  half <- function(p) (branch$lw[branch$pop == p][1] + 0.9) * 0.753 / 2 / mm_per_x   # half the drawn width, x units
  adm <- data.frame(pop = c("Spain", "Italy"), x0 = c(x[["Spain"]] + half("Spain"), x[["France"]]),
                    x1 = c(x[["France"]], x[["Italy"]] - half("Italy")),
                    prop = c(1 - rs$median, rs$median), lo = c(1 - rs$q95, rs$q05), hi = c(1 - rs$q05, rs$q95))
  adm$ymin <- t_("tm1"); adm$ymax <- t_("tm1") * 10^(band_h * adm$prop)
  adm$lab <- sprintf("%.2f\n(%.2f–%.2f)", adm$prop, adm$lo, adm$hi)

  # event times in the left margin, spread so two-line labels do not overlap (log10 units)
  ev <- data.frame(p = c("tm2", "tm1", "tiA", "tiU", "tbA", "tbU"),
                   xe = c(x[["Spain"]], x[["Spain"]], x[["Italy"]], x[["Australia"]], x[["Australia"]], x[["North America"]]))
  ev$t <- vapply(ev$p, t_, 0); ev$ok <- vapply(ev$p, id, TRUE)
  ev$lab <- vapply(ev$p, est_lab, "", unit = " gen")
  ev <- ev[order(-ev$t), ]
  ly <- log10(ev$t); gap <- 0.36
  for (i in seq_along(ly)[-1]) ly[i] <- min(ly[i], ly[i - 1] - gap)
  ev$yl <- 10^ly
  x_lab <- 0.45

  nlab <- data.frame(pop = names(x), x = x, p = c("N1", "N2", "N3", "N4", "N5"))
  nlab$lab <- vapply(nlab$p, ne_lab, ""); nlab$ok <- vapply(nlab$p, id, TRUE)
  blab <- data.frame(x = x[c("Australia", "North America")] + 0.07, y = c(t_("tiA"), t_("tiU")), p = c("NbA", "NbU"))
  blab$lab <- paste("Ne", vapply(blab$p, est_lab, "")); blab$ok <- vapply(blab$p, id, TRUE)
  grey_it <- function(ok) ifelse(ok, "grey10", "grey55")

  ggplot() +
    # dashed guide from each event to its label in the left margin (behind the branches)
    geom_segment(data = ev, aes(x = xe, xend = x_lab + 0.05, y = t, yend = t), colour = "grey70",
                 linewidth = 0.3, linetype = "22") +
    geom_segment(data = ev, aes(x = x_lab + 0.05, xend = x_lab, y = t, yend = yl), colour = "grey70", linewidth = 0.3) +
    geom_segment(data = join, aes(x = x0, xend = x1, y = y, yend = y), colour = "grey35", linewidth = 0.5) +
    geom_segment(data = branch, aes(x = x, xend = x, y = y0, yend = y1, linewidth = lw + 0.9),
                 colour = "black", lineend = "butt") +
    geom_segment(data = branch, aes(x = x, xend = x, y = y0, yend = y1, colour = pop, linewidth = lw), lineend = "butt") +
    geom_rect(data = adm, aes(xmin = x0, xmax = x1, ymin = ymin, ymax = ymax, fill = pop), colour = "black", linewidth = 0.25) +
    geom_text(data = adm, aes(x = (x0 + x1) / 2, y = ymax, label = lab), vjust = -0.3, size = 2.2 * txt,
              lineheight = 0.85, colour = "grey15") +
    geom_text(data = ev, aes(x = x_lab, y = yl, label = lab, colour = I(grey_it(ok)),
                             fontface = ifelse(ok, "plain", "italic")),
              hjust = 1, size = 2.5 * txt, lineheight = 0.85) +
    geom_text(data = nlab, aes(x = x, y = 0.62, label = lab, colour = I(grey_it(ok)),
                               fontface = ifelse(ok, "plain", "italic")), size = 2.5 * txt, lineheight = 0.85) +
    geom_text(data = blab, aes(x = x, y = y, label = lab, colour = I(grey_it(ok)),
                               fontface = ifelse(ok, "plain", "italic")),
              hjust = 0, vjust = 1.1, size = 2.4 * txt, lineheight = 0.85) +
    scale_colour_manual(values = hist_cols, guide = "none") +
    scale_fill_manual(values = hist_cols, guide = "none") +
    scale_linewidth_identity() +
    scale_x_continuous(breaks = x, labels = sprintf("%s\n(n = %d)", sub(" ", "\n", names(x)), c(10L, 11L, 30L, 38L, 103L)),
                       limits = c(-0.95, 6.15), expand = c(0, 0)) +
    scale_y_log10(breaks = c(1, 10, 100, 1000, 10000), labels = scales::label_comma(),
                  limits = c(0.4, top * 1.05)) +
    labs(x = NULL, y = "Generations before sampling (log scale)") +
    theme_bw(base_size = base) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          axis.ticks.x = element_blank(), axis.text.x = element_text(colour = "grey10", vjust = 1, lineheight = 0.9))
}
