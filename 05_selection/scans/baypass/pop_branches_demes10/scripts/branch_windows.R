# branch_windows.R  Objective windows for the ZCA peaks, to replace the hand-set under_start / under_end:
#   window = the whole local-score excursion (first tag > 0 to the last tag before the score returns to 0) extended on each
#   side by the half-decay distance of LD of the range (ld_decay.R; Australia for zca_aus, USA for zca_usa).
#   chr5 (haploblock: LD is chromosome-wide) gets no extension. A4b (KICSTOR, zoom_extra.tsv) is kept as listed.
# Compares the genes of each objective window with those of the hand-set window and flags literature-family genes that
# fall outside (reported as "adjacent" with their distance, not used to widen the window).
# Inputs:  files/c2only/{c2_peaks,c2_peak_curation,zoom_extra}.tsv ; files/ld_decay_half.tsv ; shared_files/genes/genes.tsv ;
#          go.rds ; candidates_curation/files/literature_gene_list.tsv
# Outputs: files/c2only/c2_windows_objective.tsv (one row per peak) ; files/c2only/c2_windows_genes.tsv (every gene, in/out)
# Run from the repo root (after ld_decay.R): Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_windows.R

B <- "05_selection/scans/baypass/pop_branches_demes10"; F <- file.path(B, "files/c2only")
pk <- read.delim(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character"))
cur <- read.delim(file.path(F, "c2_peak_curation.tsv"), colClasses = c(chr = "character"), fileEncoding = "UTF-8")
ze <- read.delim(file.path(F, "zoom_extra.tsv"), colClasses = c(chr = "character"), fileEncoding = "UTF-8")
ld <- read.delim(file.path(B, "files/ld_decay_half.tsv"))
flank <- setNames(ld$half_decay_bp, c(Australia = "zca_aus", USA = "zca_usa")[ld$range])
pk <- pk[pk$peak %in% cur$auto_id, ]
w <- data.frame(peak = cur$peak[match(pk$peak, cur$auto_id)], auto_id = pk$peak, lineage = pk$lineage, chr = pk$chr,
                exc_start = pk$start, exc_end = pk$end, local_score = pk$local_score,
                tier = ifelse(pk$set == "canonical (local score 99 %)", "99 %", "95 %"))
# full excursion: from its first positive tag to the last tag before the score returns to 0 (c2_peaks.R stops at the maximum)
tg <- read.delim(gzfile(file.path(F, "c2_tags.tsv.gz")), colClasses = c(chr = "character"))
w$exc_end <- mapply(function(l, ch, e) { t <- tg[tg$lineage == l & tg$chr == ch, ]; t <- t[order(t$pos), ]
  i <- which(t$pos >= e); z <- i[t$ls[i] == 0][1]; if (is.na(z)) max(t$end[i], t$pos[i]) else t$pos[z - 1] }, w$lineage, w$chr, w$exc_end)
# reverse direction: the Lindley process run from the right end of the chromosome; its excursion over the same maximal
# segment extends to the left of the segment start by the mirror tail. Window = union of both excursions (symmetric).
lindley <- function(s) { L <- numeric(length(s)); l <- 0; for (i in seq_along(s)) { l <- max(0, l + s[i]); L[i] <- l }; L }
rv <- mapply(function(l, ch, s) { t <- tg[tg$lineage == l & tg$chr == ch, ]; t <- t[order(-t$pos), ]
  t$lr <- lindley(t$score); i <- which(t$pos <= s); m <- i[1]           # first tag at/left of the segment start
  z <- i[t$lr[i] == 0][1]; c(start = if (is.na(z)) min(t$start) else t$pos[z - 1], ls_rev_max = max(t$lr[t$pos >= s - 5e6 & t$pos <= s + 5e6])) },
  w$lineage, w$chr, w$exc_start)
w$exc_start_rev <- rv["start", ]; w$ls_rev <- rv["ls_rev_max", ]
w$exc_start <- pmin(w$exc_start, w$exc_start_rev)
w$flank <- ifelse(w$chr == "chr5", 0, flank[w$lineage])
w$start <- pmax(0, w$exc_start - w$flank); w$end <- w$exc_end + w$flank
hs <- if ("hand_start" %in% names(cur)) cur$hand_start else cur$under_start; he <- if ("hand_end" %in% names(cur)) cur$hand_end else cur$under_end
w$hand_start <- hs[match(w$auto_id, cur$auto_id)]; w$hand_end <- he[match(w$auto_id, cur$auto_id)]   # Lican's hand-set windows
w <- rbind(w, data.frame(peak = ze$peak, auto_id = NA, lineage = ze$lineage, chr = ze$chr, exc_start = NA, exc_end = NA,
                         local_score = NA, tier = ze$tier, flank = NA, start = ze$start, end = ze$end, hand_start = ze$start, hand_end = ze$end, exc_start_rev = NA, ls_rev = NA)[, names(w)])
w <- w[order(w$peak), ]

genes <- read.delim("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
uninf <- function(x) is.na(x) | x == "" | grepl("^uncharacterized|^LOW QUALITY|^Uncharacterized|^Putative uncharacterized", x)
d1 <- bh$OT2_description[match(genes$id, bh$id)]; d2 <- bh$ecdy_description[match(genes$id, bh$id)]
genes$name <- sub(" isoform X\\d+$", "", ifelse(!uninf(d1), d1, ifelse(!uninf(d2), d2, NA)))
genes$name <- sub("[\r\n].*", "", genes$name)   # a few best-hit descriptions carry a line break and the next record
lit <- read.delim("05_selection/candidates_curation/files/literature_gene_list.tsv", stringsAsFactors = FALSE)
te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
genes$family <- vapply(paste(d1, d2), function(x) paste(lit$family[vapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE), logical(1))], collapse = "; "), "")
genes$family[grepl(te, d1) | grepl(te, d2)] <- ""

gl <- do.call(rbind, lapply(seq_len(nrow(w)), function(i) { p <- w[i, ]
  lo <- min(p$start, p$hand_start) - 2e5; hi <- max(p$end, p$hand_end) + 2e5
  g <- genes[genes$chr == p$chr & genes$end >= lo & genes$start <= hi, ]; if (!nrow(g)) return(NULL)
  ov <- function(a, b) g$end >= a & g$start <= b
  data.frame(peak = p$peak, lineage = p$lineage, chr = p$chr, gene = g$id, start = g$start, end = g$end, name = g$name,
             family = g$family, in_objective = ov(p$start, p$end), in_hand = ov(p$hand_start, p$hand_end),
             dist_kb = round(pmax(0, pmax(p$start - g$end, g$start - p$end)) / 1e3)) }))
gl <- gl[gl$in_objective | gl$in_hand | (gl$family != "" & gl$dist_kb <= 200), ]
w$n_genes <- as.integer(table(factor(gl$peak[gl$in_objective], levels = w$peak))[w$peak])
w$n_genes_hand <- as.integer(table(factor(gl$peak[gl$in_hand], levels = w$peak))[w$peak])
w$lit_inside <- vapply(w$peak, function(k) { x <- gl[gl$peak == k & gl$in_objective & gl$family != "", ]
  paste(unique(sprintf("%s (%s)", x$name, x$gene)), collapse = "; ") }, "")
w$lit_hand_only <- vapply(w$peak, function(k) { x <- gl[gl$peak == k & gl$in_hand & !gl$in_objective & gl$family != "", ]
  paste(unique(sprintf("%s (%s)", x$name, x$gene)), collapse = "; ") }, "")
w$lit_adjacent <- vapply(w$peak, function(k) { x <- gl[gl$peak == k & !gl$in_objective & gl$family != "", ]
  paste(unique(sprintf("%s (%s, %d kb)", x$name, x$gene, x$dist_kb)), collapse = "; ") }, "")
write.table(w, file.path(F, "c2_windows_objective.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
write.table(gl, file.path(F, "c2_windows_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
print(w[, c("peak", "chr", "start", "end", "hand_start", "hand_end", "n_genes", "n_genes_hand", "lit_hand_only", "lit_adjacent")], row.names = FALSE)
# demes10: the objective windows become the curated under_start / under_end (read by the panel, zooms and frequency
# panel); hand_start / hand_end keep the first window (the c2_peaks.R core of branch_ids.R) when there is no hand window
if (!"hand_start" %in% names(cur)) { cur$hand_start <- cur$under_start; cur$hand_end <- cur$under_end }
i <- match(cur$peak, w$peak); cur$under_start <- w$start[i]; cur$under_end <- w$end[i]
write.table(cur, file.path(F, "c2_peak_curation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
message("branch_windows.R completed successfully")
