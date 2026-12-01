# branch_ids.R  Published ids of the country-level ZCA peaks: A1, A2, ... (Australia, zca_aus) and N1, N2, ... (North
# America, zca_usa), numbered along the genome over the local-score peaks at 95 and 99 % (one id per triangle of the
# manhattan). Writes them into files/c2only/c2_peak_curation.tsv (read by c2_panel.R, c2_zooms.R and the frequency
# panel), keeping the hand-curated windows and labels already there; extra zoom windows inside a peak (zoom_extra.tsv)
# get the id of their peak plus "b".
# Run from the repo root after c2_peaks.R: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_ids.R

suppressPackageStartupMessages(library(data.table))
F <- "05_selection/scans/baypass/pop_branches_demes10/files/c2only"
pre <- c(zca_aus = "A", zca_usa = "N")
pk <- fread(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character"))[lineage %in% names(pre) & criterion == "local score"]
chroms <- unique(fread(file.path(F, "c2_localscore_null.tsv"), colClasses = c(chr = "character"))$chr)
setorder(pk[, o := match(chr, chroms)], lineage, o, start)
pk[, id := paste0(pre[lineage], seq_len(.N)), by = lineage]
cf <- file.path(F, "c2_peak_curation.tsv")
old <- if (file.exists(cf)) fread(cf, encoding = "UTF-8") else data.table(auto_id = character(0))
cur <- pk[, .(lineage, auto_id = peak, peak = id, chr, under_start = core_start, under_end = core_end, cherry_genes = "", cherry_labels = "", window_label = "")]
k <- match(cur$auto_id, old$auto_id); i <- which(!is.na(k))
for (v in c("under_start", "under_end", "cherry_genes", "cherry_labels", "window_label")) if (v %in% names(old)) set(cur, i, v, old[[v]][k[i]])
fwrite(cur, cf, sep = "\t")
ze <- file.path(F, "zoom_extra.tsv")
if (file.exists(ze)) { x <- fread(ze, encoding = "UTF-8", colClasses = c(chr = "character"))
  x[, parent := fifelse(peak %in% cur$auto_id, peak, sub("b$", "", peak))]
  x[, peak := paste0(cur$peak[match(fifelse(is.na(match(parent, cur$auto_id)), cur$auto_id[match(parent, cur$peak)], parent), cur$auto_id)], "b")]
  fwrite(x[, !"parent"], ze, sep = "\t") }
print(cur[, .(lineage, auto_id, peak, chr, under_start, under_end, cherry_labels)])
message("branch_ids.R completed successfully")
