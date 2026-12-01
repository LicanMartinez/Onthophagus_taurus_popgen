# gone_range_plot.R  GONE Ne(t) per invaded range, one panel per deme
# -----------------------------------------------------------------------------
# Same device as B. terrestris' gone_net_plot_by_group.R (Ne_trajectory_Sur_linear.png):
# one figure per range (Australia, North America), one panel per deme, and in
# every panel three tiers, dimmest to sharpest:
#   1. every deme of the OTHER ranges (incl. the native demes) -- thin grey,
#   2. this range's other demes -- thin, in the range colour,
#   3. the panel's own deme -- thick and outlined, on top.
# x = calendar year at cMMb = 3 and 1 generation/year (sampling = 2020), so a
# gen/yr of 2.5 would compress every curve toward the present.
# INCLUDE_AGG = TRUE adds a FIRST panel with the pooled range (Australia / USA).
#
# Input:  04_demography/gone/files/subpops/Output_Ne_<DEME>_cM3
# Output: 04_demography/gone/files/subpops/Ne_trajectory_{Australia,USA}_linear.png

source("project_tools/config.R")

INCLUDE_AGG <- TRUE
CMMB  <- params$gone_cmmb
YEAR0 <- params$sampling_year
XMIN  <- YEAR0 - 150
GEN_MEAS <- 10                       # below this GONE extrapolates (hc = 0.05)

read_gone <- function(path) {
  tag <- sub("^Output_Ne_", "", basename(path))
  ln  <- readLines(path, warn = FALSE)
  ln  <- ln[grepl("^[0-9]+\\s", ln)]
  df  <- utils::read.table(text = paste(ln, collapse = "\n"), col.names = c("generation", "Ne"))
  df$pop <- sub("_cM[0-9.]+$", "", tag)
  df
}
# The last GEN_MEAS - 1 generations (GONE extrapolation) are drawn dashed, continuing
# the solid trajectory: the row at GEN_MEAS goes into both pieces so they join.
add_tail <- function(d) {
  rbind(transform(d[d$generation >= GEN_MEAS, ], seg = "measured"),
        transform(d[d$generation <= GEN_MEAS, ], seg = "extrapolated"))
}
tail_lt <- scale_linetype_manual(values = c(measured = "solid", extrapolated = "22"), guide = "none")

files <- list.files(dir_gone_subpops, pattern = paste0("^Output_Ne_.*_cM", CMMB, "$"), full.names = TRUE)
ne <- dplyr::bind_rows(lapply(files, read_gone)) %>%
  dplyr::mutate(year = YEAR0 - (generation - 1)) %>%
  dplyr::filter(year >= XMIN)

ranges <- list(
  Australia = list(demes = c(Australia_West = "West", Australia_East = "East",
                             Australia_Canberra = "Canberra"),
                   cols  = aus_region_cols[c("West", "East", "Canberra")],
                   range_col = unname(global_pca_cols["Australia"]),
                   agg = "Australia", title = "Australia",
                   band = c(1965, 1975), blab = "releases 1965-1975",
                   vline = numeric(0), vlab = character(0)),
  USA = list(demes = c(USA_Florida = "Florida", USA_east = "East",
                       USA_midWest = "Mid-West"),
             cols  = usa_region_cols[c("Florida", "East", "Mid-West")],
             range_col = "#008B00",
             agg = "USA", title = "North America",
             band = NULL, blab = NULL,
             vline = 1971, vlab = "Florida 1971 (first record)"))
all_demes <- c(names(ranges$Australia$demes), names(ranges$USA$demes),
               "Spain", "France", "Italy")

for (r in names(ranges)) {
  R <- ranges[[r]]
  panels <- R$demes
  if (INCLUDE_AGG) panels <- c(setNames("All demes pooled", R$agg), panels)
  n_of <- function(p) {
    f <- file.path(dir_deme_popmaps, paste0("samples_", p, ".txt"))
    sum(nzchar(trimws(readLines(f, warn = FALSE))))
  }
  labs_p <- sprintf("%s (n = %d)", panels, vapply(names(panels), n_of, integer(1)))
  names(labs_p) <- names(panels)

  focal <- ne %>% dplyr::filter(pop %in% names(panels)) %>%
    dplyr::mutate(panel = factor(labs_p[pop], levels = labs_p)) %>%
    add_tail()
  bg_other <- ne %>% dplyr::filter(pop %in% all_demes, !pop %in% names(R$demes))
  bg_same  <- ne %>% dplyr::filter(pop %in% names(R$demes))
  focal_cols <- c(setNames(unname(R$cols), names(R$demes)), setNames(R$range_col, R$agg))

  p <- ggplot(focal, aes(year, Ne, group = interaction(pop, seg))) +
    geom_step(data = bg_other, aes(year, Ne, group = pop), inherit.aes = FALSE,
              linewidth = 0.3, alpha = 0.35, colour = "grey60") +
    geom_step(data = bg_same, aes(year, Ne, group = pop), inherit.aes = FALSE,
              linewidth = 0.35, alpha = 0.8, colour = R$range_col) +
    geom_step(data = focal[focal$seg == "measured", ], linewidth = 1.6, colour = "grey10") +   # outline
    geom_step(aes(colour = pop, linetype = seg), linewidth = 0.9) +
    scale_colour_manual(values = focal_cols, guide = "none") + tail_lt +
    { if (!is.null(R$band)) list(
        annotate("rect", xmin = R$band[1], xmax = R$band[2], ymin = 0, ymax = Inf,
                 fill = "#B2182B", alpha = 0.12),
        annotate("text", x = R$band[1], y = Inf, label = R$blab, angle = 90,
                 vjust = -0.4, hjust = 1.05, size = 2.6, colour = "grey30")) } +
    geom_vline(xintercept = R$vline, linetype = "dashed", colour = "grey40") +
    geom_text(data = data.frame(x = R$vline, label = R$vlab),
              aes(x, Inf, label = label), inherit.aes = FALSE,
              angle = 90, vjust = -0.4, hjust = 1.05, size = 2.6, colour = "grey30") +
    scale_x_continuous(breaks = seq(XMIN, YEAR0, 25)) +
    scale_y_log10() +
    coord_cartesian(xlim = c(XMIN, YEAR0)) +
    facet_wrap(~ panel, nrow = 1) +
    # GONE, cM/Mb = CMMB, 1 generation/year; dashed = last GEN_MEAS - 1 generations
    # (extrapolated, hc = 0.05); thin lines = other demes (this range in colour, rest grey).
    labs(x = "Year", y = "Effective population size") +
    theme_bw(base_size = 11) +
    theme(strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 90, vjust = 0.5),
          panel.grid.minor = element_blank())

  out <- file.path(dir_gone_subpops_res, paste0("Ne_trajectory_", r, "_linear.png"))
  ggsave(out, p, bg = "white", units = "cm", dpi = 400,
         width = 6 + 6 * length(panels), height = 12)
  message("Saved: ", out)
}
message("gone_range_plot.R completed successfully")

# --- Pooled ranges together: Australia vs USA, one panel ----------------------
# No facets, no background demes, no outline. Each range's introduction is
# drawn in its own colour: Australia as a shaded band (releases 1965-1975) with
# dashed edges, North America as a dashed line at the 1971 first record.
agg_cols <- c(Australia = unname(global_pca_cols["Australia"]), USA = "#008B00")
agg_labs <- c(Australia = "Australia (n = 38)", USA = "North America (n = 103)")
agg <- ne %>% dplyr::filter(pop %in% names(agg_cols)) %>% add_tail()

p_agg <- ggplot(agg, aes(year, Ne, colour = pop, linetype = seg, group = interaction(pop, seg))) +
  annotate("rect", xmin = 1965, xmax = 1975, ymin = 0, ymax = Inf,
           fill = agg_cols[["Australia"]], alpha = 0.12) +
  geom_vline(xintercept = c(1965, 1975), linetype = "dashed",
             colour = agg_cols[["Australia"]], alpha = 0.8) +
  geom_vline(xintercept = 1971, linetype = "dashed", colour = agg_cols[["USA"]]) +
  annotate("text", x = 1965, y = Inf, label = "Australia: releases 1965-1975", angle = 90,
           vjust = -0.4, hjust = 1.05, size = 3, colour = agg_cols[["Australia"]]) +
  annotate("text", x = 1971, y = Inf, label = "North America: first record 1971", angle = 90,
           vjust = 1.4, hjust = 1.05, size = 3, colour = agg_cols[["USA"]]) +
  geom_step(linewidth = 1.1, alpha = 0.8) +
  scale_colour_manual(values = agg_cols, labels = agg_labs, name = NULL,
                      guide = guide_legend(override.aes = list(linetype = "solid"))) + tail_lt +
  scale_x_continuous(breaks = seq(XMIN, YEAR0, 25)) +
  scale_y_log10(labels = scales::label_comma()) +
  annotation_logticks(sides = "l", linewidth = 0.3) +
  coord_cartesian(xlim = c(XMIN, YEAR0)) +
  labs(x = "Year", y = "Effective population size") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

out_agg <- file.path(dir_gone_subpops_res, "Ne_trajectory_pooled_ranges_linear.png")
ggsave(out_agg, p_agg, bg = "white", units = "cm", dpi = 400, width = 20, height = 13)
message("Saved: ", out_agg)

# --- Same, faceted vertically by cM/Mb ------------------------------------------
# GONE's time axis scales with cM/Mb (no linkage map exists for O. taurus), so
# each row is the same data read through a different recombination rate.
files_all <- list.files(dir_gone_subpops, pattern = "^Output_Ne_(Australia|USA)_cM[0-9.]+$", full.names = TRUE)
agg_all <- dplyr::bind_rows(lapply(files_all, function(f) {
  d <- read_gone(f); d$cMMb <- as.numeric(sub("^.*_cM", "", basename(f))); d })) %>%
  dplyr::mutate(year = YEAR0 - (generation - 1),
                cm_lab = factor(paste0("cM/Mb = ", cMMb),
                                levels = paste0("cM/Mb = ", sort(unique(cMMb))))) %>%
  dplyr::filter(year >= XMIN) %>%
  add_tail()

p_agg_cm <- p_agg %+% agg_all +
  facet_grid(cm_lab ~ .)
out_agg_cm <- file.path(dir_gone_subpops_res, "Ne_trajectory_pooled_ranges_by_cMMb_linear.png")
ggsave(out_agg_cm, p_agg_cm, bg = "white", units = "cm", dpi = 400, width = 20, height = 26)
message("Saved: ", out_agg_cm)
