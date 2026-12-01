# branch_curation_seed.R  First curation of the demes10 ZCA peaks (D15), run once after branch_ids.R and before
# branch_windows.R: maps each new id to the demes9 ids (pop_branches/) whose objective window it overlaps, carries over
# their curated labels (cherry_genes / cherry_labels / window_label), and writes files/c2only/zoom_extra.tsv with the
# two extra zoom windows: A4b-like KICSTOR (chr7 26.45-26.77 Mb, inside the JHAMT excursion, as in demes9) and the
# dsx flank of the chr7 7.7 Mb North American peak (doublesex jg10020 + jg10022 and prospero jg10023, 7.50-7.60 Mb).
# Labels are a starting point for Lican's review; rerunning overwrites them.
# Outputs: files/c2only/{c2_peak_curation.tsv (+ demes9_ids), zoom_extra.tsv, demes9_id_map.tsv}
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_curation_seed.R

suppressPackageStartupMessages(library(data.table))
F <- "05_selection/scans/baypass/pop_branches_demes10/files/c2only"; F9 <- "05_selection/scans/baypass/pop_branches/files/c2only"
cur <- fread(file.path(F, "c2_peak_curation.tsv"), encoding = "UTF-8", colClasses = c(chr = "character"))
old <- fread(file.path(F9, "c2_peak_curation.tsv"), encoding = "UTF-8", colClasses = c(chr = "character"))
w9 <- fread(file.path(F9, "c2_windows_objective.tsv"), encoding = "UTF-8", colClasses = c(chr = "character"))
cur[, demes9_ids := sapply(seq_len(.N), function(i) { w <- w9[lineage == cur$lineage[i] & chr == cur$chr[i] &
  start <= cur$under_end[i] & end >= cur$under_start[i]]; paste(w$peak, collapse = ",") })]
for (v in c("cherry_genes", "cherry_labels", "window_label")) cur[, (v) := sapply(demes9_ids, function(d) {
  x <- old[[v]][old$peak %in% strsplit(d, ",")[[1]]]; x <- x[!is.na(x) & x != ""]; paste(unique(x), collapse = "; ") })]
dsx <- cur[lineage == "zca_usa" & chr == "chr7" & under_start < 7.8e6 & under_end > 7.6e6]$peak
cur[peak == dsx, `:=`(cherry_genes = "doublesex;homeobox protein prospero", cherry_labels = "dsx; prospero (flank)", window_label = "")]
jh <- cur[lineage == "zca_aus" & chr == "chr7" & under_start < 24.7e6 & under_end > 24.6e6]$peak
cur[peak == jh, window_label := "JHAMT; JH esterase"]
fwrite(cur, file.path(F, "c2_peak_curation.tsv"), sep = "\t")
fwrite(data.table(lineage = c("zca_aus", "zca_usa"), peak = c(paste0(jh, "b"), paste0(dsx, "b")), chr = "chr7",
                  start = c(26450000, 7500000), end = c(26770000, 7600000), tier = c("99 %", "95 %"),
                  cherry_genes = c("KICSTOR complex protein kaptin", "doublesex;homeobox protein prospero"),
                  cherry_labels = c("TOR pathway (KICSTOR)", "dsx; prospero")), file.path(F, "zoom_extra.tsv"), sep = "\t")
mp <- rbind(cur[, .(lineage, demes10 = peak, demes9 = demes9_ids)],
            w9[!peak %in% unlist(strsplit(cur$demes9_ids, ",")), .(lineage, demes10 = "-", demes9 = peak)])
fwrite(mp, file.path(F, "demes9_id_map.tsv"), sep = "\t"); print(mp)
message("branch_curation_seed.R completed successfully")
