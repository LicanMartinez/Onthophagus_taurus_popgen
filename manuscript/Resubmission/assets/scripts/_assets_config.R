# =============================================================================
# _assets_config.R  Shared setup for the Resubmission paper/asset renderers
# =============================================================================
# Mirror of Bombus_popgen/1_BdahlbomiiAnalysis/paper/assets/scripts/_assets_config.R,
# adapted to this project's layout: manuscript/ plays the role of paper/ and sits
# at the repo root next to the analysis branches. Renderers run with WORKING DIR =
# the repo root Onthophagus/ (like every analysis script), so that
# source("project_tools/config.R") and the dir_* constants resolve:
#
#   # from .../Onthophagus  (add R to PATH first):
#   Rscript manuscript/Resubmission/assets/scripts/fig_demography.R
#
# Asset renderers are THIN: they read the persisted <branch>/<analysis>/files/*.rds|csv produced by
# the analysis branches and only reshape / style / lay out (combine panels, fix sizes,
# strip titles). NO heavy recomputation (PCA, ABC, GONE, scans) here.
# Every figure is saved WITHOUT a baked-in title/subtitle; captions live in the manuscript .md.
# Live renderers and the figure -> file -> source manifest: manuscript/Resubmission/CLAUDE.md.
# Retired submission-era renderers (PBS/CLR/convergence/RNAseq) are in assets/zz_legacy/scripts/.
# =============================================================================

source("project_tools/config.R")   # libraries, params, palettes, helpers, dir_*, metadata

# --- Output dirs (relative to the repo root) -------------------------------------
assets_fig_dir <- "manuscript/Resubmission/assets/figures"
assets_tab_dir <- "manuscript/Resubmission/assets/tables"
for (d in c(assets_fig_dir, assets_tab_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# --- Display labels ----------------------------------------------------------
# Canonical population order used across figures/tables.
pop_levels  <- c("Spain", "France", "Italy", "Australia", "North America")
pbs_pops    <- c("Australia", "Italy", "North America")   # PBS / CLR triplet

# --- Save helpers ------------------------------------------------------------
# out_dir: the analysis branch's out/ dir (dir_<x>). Every paper figure/table is
# also written there, so each branch's out/ holds the final version of its own figures.

# Save a ggplot/patchwork as a title-free PNG (white background, fallback) + SVG (vector, for
# submission) + PDF under assets/figures/.
save_fig <- function(plot, name, width = 18, height = 20, dpi = 400, pdf = TRUE, svg = TRUE,
                     out_dir = NULL) {
  png <- file.path(assets_fig_dir, paste0(name, ".png"))
  ggsave(png, plot, width = width, height = height, units = "cm", dpi = dpi, bg = "white")
  files <- png
  if (svg) {
    svgf <- file.path(assets_fig_dir, paste0(name, ".svg"))
    ok <- try(ggsave(svgf, plot, width = width, height = height, units = "cm", bg = "white",
                     device = svglite::svglite), silent = TRUE)
    if (!inherits(ok, "try-error")) files <- c(files, svgf)
  }
  if (pdf) {
    pdff <- file.path(assets_fig_dir, paste0(name, ".pdf"))
    ok <- try(ggsave(pdff, plot, width = width, height = height, units = "cm", bg = "white"),
              silent = TRUE)
    if (!inherits(ok, "try-error")) files <- c(files, pdff)
  }
  message("Saved figure asset: ", png)
  # Copied, not re-drawn: a second draw would re-run ggrepel and place labels differently.
  if (!is.null(out_dir)) {
    # Figures belong in the analysis' results/, never files/ (reorg v2): callers pass
    # dir_<x> (= files/), so map it here once instead of in every renderer.
    out_dir <- sub("/files(/|$)", "/results\\1", out_dir)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(files, out_dir, overwrite = TRUE)
    message("Copied to: ", out_dir)
  }
  invisible(png)
}

# Write a table asset: TSV (Lican 2026-10-24: every asset table is tab-separated) + optional styled HTML.
# Renderer tables are the raw data behind the md tables: they go to assets/tables/source/; the tables as the paper
# shows them are exported from the md to assets/tables/ by tables_from_md.R.
save_tab <- function(df, name, html = NULL, out_dir = NULL) {
  dir.create(file.path(assets_tab_dir, "source"), showWarnings = FALSE)
  csv <- file.path(assets_tab_dir, "source", paste0(name, ".tsv"))
  utils::write.table(df, csv, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
  message("Saved table asset: ", csv)
  if (!is.null(out_dir)) {
    utils::write.table(df, file.path(out_dir, paste0(name, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
    message("Saved table: ", file.path(out_dir, paste0(name, ".tsv")))
  }
  if (!is.null(html)) {
    htmlf <- file.path(assets_tab_dir, paste0(name, ".html"))
    try(gt::gtsave(html, htmlf), silent = TRUE)
    message("Saved table asset: ", htmlf)
  }
  invisible(csv)
}

# Title-free Manhattan theme (shared by PBS / CLR scans).
theme_asset_manhattan <- function(base = 9) {
  theme_bw(base_size = base) +
    theme(plot.title = element_blank(), plot.subtitle = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.spacing.y = unit(0.12, "lines"),
          strip.background = element_rect(fill = "grey95", color = "grey70"),
          strip.text.y = element_text(size = 8, angle = 0),
          legend.position = "bottom")
}

message("_assets_config.R loaded (assets_fig_dir=", assets_fig_dir, ")")
