# c2_zooms_pdf.R  The C2-only zooms (c2_zooms.R) compiled into one A4 PDF for review, one per page, Australia then North
# America, each with a header (peak, support tier, core, max C2 and local score) and room under the figure for pen notes.
# Variant (as c2_zooms.R): OT_C2_OUT + OT_C2_RUN read <OUT>/c2only_zooms_<run>/ and <OUT>/files/c2only/; zoom_extra.tsv
# windows (OT_ZOOM_EXTRA) are matched by their id.
# Inputs:  baypass/<set>/c2only_zooms/*.png ; baypass/<set>/files/c2only/{c2_peaks,c2_p90_excursions,c2_peak_curation}.tsv
# Outputs: baypass/<set>/c2only_zooms/c2only_zooms.pdf (variant: <OUT>/c2only_zooms_<run>/c2only_zooms_<run>.pdf)
# Run from the repo root (after c2_zooms.R): Rscript 05_selection/scans/baypass/shared_scripts/c2_zooms_pdf.R

suppressPackageStartupMessages({ library(png); library(grid) })
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
set <- Sys.getenv("OT_C2_SET", "demes9"); OUT <- Sys.getenv("OT_C2_OUT", ""); run <- Sys.getenv("OT_C2_RUN", "")
if (nzchar(OUT)) { D <- file.path(OUT, Sys.getenv("OT_C2_ACC", ""), paste0("c2only_zooms_", run)); F <- file.path(OUT, "files/c2only") } else {   # OT_C2_ACC as c2_zooms.R
  D <- bp_dir(set, "c2only_zooms"); F <- bp_dir(set, "files/c2only") }
pk <- read.delim(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character")); pk <- pk[!is.na(pk$peak), ]
y9 <- read.delim(file.path(F, "c2_p90_excursions.tsv"), colClasses = c(chr = "character"))
cf <- file.path(F, "c2_peak_curation.tsv")
cur <- if (file.exists(cf)) read.delim(cf, stringsAsFactors = FALSE, fileEncoding = "UTF-8") else data.frame(peak = character(0), auto_id = character(0), under_start = numeric(0), under_end = numeric(0))
ze <- Sys.getenv("OT_ZOOM_EXTRA", ""); zx <- if (nzchar(ze)) read.delim(ze, stringsAsFactors = FALSE, fileEncoding = "UTF-8") else NULL
fs <- list.files(D, pattern = "\\.png$", full.names = TRUE)
# id = the file-name field that is a known (published or automatic) peak id
known <- c(cur$peak, cur$auto_id, pk$peak, y9$peak, zx$peak)
id <- sapply(strsplit(sub("\\.png$", "", basename(fs)), "_"), function(w) { c2 <- paste(head(w, -1), w[-1], sep = "_")
  h <- c(w, c2)[c(w, c2) %in% known]; if (length(h)) h[1] else NA })
pub <- id; k <- match(id, cur$peak); id[!is.na(k)] <- cur$auto_id[k[!is.na(k)]]
ord <- order(grepl("^(CN|U|N)", pub), as.integer(sub("^[A-Z]+([0-9]+).*", "\\1", pub)), pub); fs <- fs[ord]; id <- id[ord]; pub <- pub[ord]
us <- cur$under_start[match(pub, cur$peak)]; ue <- cur$under_end[match(pub, cur$peak)]
if (!is.null(zx)) { j <- match(pub, zx$peak); us[!is.na(j)] <- zx$start[j[!is.na(j)]]; ue[!is.na(j)] <- zx$end[j[!is.na(j)]] }
f_out <- file.path(D, if (nzchar(OUT)) paste0("c2only_zooms_", run, ".pdf") else "c2only_zooms.pdf"); pdf(f_out, width = 8.27, height = 11.69)   # A4 portrait
for (k in seq_along(fs)) {
  p <- pk[pk$peak %in% id[k], ]; q <- y9[y9$peak %in% id[k], ]
  hdr <- if (nrow(p)) sprintf("%s  %s  %s:%.2f-%.2f Mb  [%s]   stat max %.1f   local score %s (99 %% null %.2f)", p$lineage, p$peak, p$chr, p$start / 1e6, p$end / 1e6,
                              p$set, p$c2_max, ifelse(is.na(p$local_score), "-", sprintf("%.2f", p$local_score)), ifelse(is.na(p$thr99), NaN, p$thr99))
         else if (nrow(q)) sprintf("%s  %s  %s:%.2f Mb  [90 %% local-score excursion]   local score %.2f", q$lineage, q$peak, q$chr, q$pos / 1e6, q$local_score)
         else sprintf("%s  (window inside a peak)", pub[k])
  if (!is.na(id[k]) && id[k] != pub[k]) hdr <- sub(paste0("  ", id[k], "  "), sprintf("  %s (auto %s)  ", pub[k], id[k]), hdr, fixed = TRUE)
  if (!is.na(us[k])) hdr <- paste0(hdr, sprintf("\nshaded window: %.2f-%.2f Mb", us[k] / 1e6, ue[k] / 1e6))
  grid.newpage(); grid.text(hdr, x = 0.03, y = 0.985, just = c("left", "top"), gp = gpar(fontsize = 8))
  grid.raster(readPNG(fs[k]), y = 0.95, width = unit(0.94, "npc"), vjust = 1)   # fit the page width (height 0.8 npc cropped the right side)
}
invisible(dev.off()); message("c2_zooms_pdf.R -> ", f_out)
