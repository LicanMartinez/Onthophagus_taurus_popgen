# c2_compare_sets.R  Which C2-only local-score peaks each deme configuration finds, and at which threshold.
# Per set and lineage, every Lindley excursion of the RAD-tag local score (c2_peaks.R, c2_tags.tsv.gz) whose maximum
# passes the chromosome's 90 % null quantile (c2_localscore_null.tsv) is a peak; peaks of different sets whose maxima
# (the tag where the excursion peaks, +- 150 kb) overlap are one locus (spans would chain neighbouring loci, as the
# demes7b excursion that runs from JHAMT to KICSTOR). Genes = those of the peaks' cores (span +- 100 kb). Level = highest null quantile passed (99 / 95 / 90 %).
# Only reads c2_peaks.R outputs: peak calls and ids of each set are unchanged (90 % is reported here only).
# Inputs:  baypass/<set>/files/c2only/{c2_tags.tsv.gz, c2_localscore_null.tsv, c2_candidate_genes.tsv}
# Outputs: baypass/zz_exploratory/deme_sets/comparisons/files/c2_sets_loci.tsv (long: locus x set, level, local score) and
#          c2_sets_table.tsv (wide: one row per locus, one column per set; genes = literature families or the
#          first described genes of the locus in any set's candidate table)
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_compare_sets.R

source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
pad <- 100e3
sets <- c("demes9", "demes10", "demes9b", "demes7u", "countries5", "demes7b")
chroms <- c(paste0("chr", 1:3), "chr5", "Schr6", "chr7", "chr8", "chr10", "chr11")

pk <- do.call(rbind, lapply(sets, function(s) {
  F <- bp_dir(s, "files/c2only")
  tg <- read.delim(gzfile(file.path(F, "c2_tags.tsv.gz")), colClasses = c(chr = "character"))
  nl <- read.delim(file.path(F, "c2_localscore_null.tsv"), colClasses = c(chr = "character"))
  if (is.null(nl$thr90)) stop(s, ": re-run c2_peaks.R (no thr90 column)")
  do.call(rbind, lapply(split(tg, list(tg$lineage, tg$chr), drop = TRUE), function(t) {
    th <- nl[nl$chr == t$chr[1], ]; ex <- cumsum(c(1, head(t$ls, -1) == 0))
    do.call(rbind, lapply(unique(ex), function(e) { w <- which(ex == e); m <- w[which.max(t$ls[w])]
      if (t$ls[m] <= th$thr90) return(NULL); first <- w[t$ls[w] > 0][1]
      data.frame(set = s, lineage = t$lineage[1], chr = t$chr[1], start = t$start[first], end = t$end[m],
                 local_score = round(t$ls[m], 2),
                 level = if (t$ls[m] > th$thr99) "99" else if (t$ls[m] > th$thr95) "95" else "90") }))
  }))
}))
pk$core_start <- pmax(0, pk$start - pad); pk$core_end <- pk$end + pad
pk$m_start <- pk$end - 150e3; pk$m_end <- pk$end + 150e3   # around the excursion maximum (end = tag of the max)

# loci: overlapping cores of the same lineage and chromosome, across sets
pk <- pk[order(pk$lineage, match(pk$chr, chroms), pk$m_start), ]
grp <- integer(nrow(pk)); g <- 0; end <- -Inf
for (i in seq_len(nrow(pk))) {
  new <- i == 1 || pk$lineage[i] != pk$lineage[i - 1] || pk$chr[i] != pk$chr[i - 1] || pk$m_start[i] > end
  if (new) { g <- g + 1; end <- pk$m_end[i] } else end <- max(end, pk$m_end[i]); grp[i] <- g }
pk$locus <- grp
loc <- do.call(rbind, lapply(split(pk, pk$locus), function(x)
  data.frame(locus = x$locus[1], lineage = x$lineage[1], chr = x$chr[1], start = min(x$end), end = max(x$end),
             core_start = min(x$core_start), core_end = max(x$core_end))))

# genes of a locus: literature families first, else the first described non-TE genes, from any set's gene table
gn <- do.call(rbind, lapply(sets, function(s) read.delim(bp_dir(s, "files/c2only/c2_candidate_genes.tsv"),
                                                          colClasses = c(chr = "character"), stringsAsFactors = FALSE)))
gn <- gn[!(gn$te_like %in% c(TRUE, "TRUE")) & !duplicated(gn$gene), ]
loc$genes <- sapply(seq_len(nrow(loc)), function(i) { l <- loc[i, ]
  g <- gn[gn$lineage == l$lineage & gn$chr == l$chr & gn$end >= l$core_start & gn$start <= l$core_end, ]
  lf <- unique(unlist(strsplit(g$lit_family[g$lit_family != ""], "; ")))
  if (length(lf)) return(paste(lf, collapse = "; "))
  d <- unique(sub(" isoform.*", "", g$OT2_description[!is.na(g$OT2_description) & !grepl("uncharacterized|hypothetical", g$OT2_description)]))
  paste(head(d, 3), collapse = "; ") })

D <- bp_dir("comparisons", "files"); dir.create(D, recursive = TRUE, showWarnings = FALSE)
write.table(pk[, c("locus", "set", "lineage", "chr", "start", "end", "local_score", "level")], file.path(D, "c2_sets_loci.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
# wide: best level per locus x set ("-" = no excursion above the 90 % quantile)
best <- tapply(seq_len(nrow(pk)), list(pk$locus, pk$set), function(i) {
  j <- i[which.max(pk$local_score[i])]; sprintf("%s (%.1f)", pk$level[j], pk$local_score[j]) })
w <- data.frame(loc[, c("locus", "lineage", "chr")], Mb = sprintf("%.2f-%.2f", loc$start / 1e6, loc$end / 1e6),
                genes = loc$genes, check.names = FALSE)
for (s in sets) w[[s]] <- ifelse(is.na(best[as.character(loc$locus), s]), "-", best[as.character(loc$locus), s])
w$n_99 <- rowSums(sapply(sets, function(s) startsWith(w[[s]], "99")))
w$n_any <- rowSums(sapply(sets, function(s) w[[s]] != "-"))
write.table(w, file.path(D, "c2_sets_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(w[, setdiff(names(w), "genes")], row.names = FALSE)
message("c2_compare_sets.R completed successfully")
