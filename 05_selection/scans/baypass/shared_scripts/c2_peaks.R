# c2_peaks.R  C2-only candidate set (sensitivity to D13): genome-wide peaks from the drift-calibrated BayPass C2
# alone, with no DCMS / PBS / pi / CLR / LD (metrics not corrected for structure and demography).
# Contrast per lineage = its ABC source, as in the canonical panel: Australia vs Italy, USA vs Australia (demes9,
# chr5 under the autosomal Omega). Two peak criteria, both genome-wide (D13 only looked inside the zoom regions):
#   stack (as D13)  = SNPs above POD 99.9 % chained by gaps <= OT_C2_GAP (50 kb), >= OT_C2_STACK (3) SNPs
#   local score     = Fariello et al. 2017 (Mol Ecol 26:3700) on RAD tags: SNPs < 1 kb apart form a tag, tag
#                     p = Sidak of its smallest POD empirical p (1-(1-pmin)^k), score = -log10 p - OT_LS_XI (1; with 2 nothing passes),
#                     Lindley process along each chromosome. Null = the same on i.i.d. uniform tag p with the real
#                     number of tags per chromosome (OT_LS_NSIM draws); a peak is significant if its excursion
#                     maximum exceeds the chromosome's 99 % null quantile. Span = first tag of the excursion to its
#                     maximum. Tags are ~ unlinked (README), and Sidak within a tag is conservative.
# Core of a peak = span +- OT_PAD (100 kb); every gene model overlapping it is listed. Annotation comes after
# detection and never selects peaks: literature families of candidates_curation (literature_gene_list.tsv) and TE flag.
# Inputs:  baypass/pop_contrasts/files/baypass_snps.tsv.gz ; consensus/files/peaks_sigma50.tsv (D13, for comparison) ;
#          shared_files/genes/genes.tsv ; 03_furtherProcessing/gene_models/go.rds ;
#          ../candidates_curation/files/literature_gene_list.tsv
# Outputs: baypass/<set>/files/c2only/c2_peaks.tsv, c2_candidate_genes.tsv, c2_vs_d13.tsv, c2_tags.tsv.gz,
#          c2_localscore_null.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_peaks.R

# Robustness variants (c2_robustness.R): OT_C2_SET (demes9 | countries5), OT_C2_CTR_AUS / OT_C2_CTR_NA (contrasts),
# OT_TAG_P (sidak | simes | random = one random SNP per tag), OT_C2_RUN (non-empty and not the set name -> <set>/files/c2only/robustness/<run>/).
S <- "05_selection/scans"; run <- Sys.getenv("OT_C2_RUN", ""); bp_set <- Sys.getenv("OT_C2_SET", "demes9")
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
OUT <- Sys.getenv("OT_C2_OUT", "")   # output root other than the set dir (pop_branches); no robustness/ subdir
O <- if (nzchar(OUT)) file.path(OUT, "files/c2only") else bp_dir(bp_set, "files/c2only", if (nzchar(run) && run != bp_set) file.path("robustness", run) else "")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
tag_p <- Sys.getenv("OT_TAG_P", "sidak")
ev <- function(k, d) as.numeric(Sys.getenv(k, d))
c2_gap <- ev("OT_C2_GAP", "50") * 1e3; c2_stack <- ev("OT_C2_STACK", "3"); pad <- ev("OT_PAD", "100") * 1e3
split_gap <- ev("OT_LS_SPLIT_GAP", "0") * 1e6   # > 0: the Lindley restarts after a tag-free gap this long (Mb; centromeres)
xi <- ev("OT_LS_XI", "1"); nsim <- ev("OT_LS_NSIM", "2000"); alpha <- ev("OT_LS_ALPHA", "0.01"); tag_gap <- 1e3
set.seed(20261020)

# OT_C2_BP = another per-SNP table (e.g. usa_contrasts/baypass_snps_usa.tsv.gz); OT_C2_EXTRA = comma-separated extra
# contrasts in it, each scanned as one more "lineage" named after the contrast (peak ids CX1.., CX2.., ...)
bp <- read.delim(gzfile(Sys.getenv("OT_C2_BP", bp_dir(bp_set, "files/baypass_snps.tsv.gz"))), colClasses = c(CHROM = "character"))
bp <- bp[!(bp$comp == "chr5" & bp$omega == "chr5"), ]
chroms <- unique(bp$CHROM)
genes <- read.delim(file.path(S, "shared_files/genes/genes.tsv"), colClasses = c(chr = "character", id = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
lit <- read.delim("05_selection/candidates_curation/files/literature_gene_list.tsv", stringsAsFactors = FALSE)
d13 <- read.delim(file.path(S, "other_metrics/consensus_dcms_baypass/files/peaks_sigma50.tsv"), colClasses = c(chr = "character"))
lin <- list(Australia = list(c2 = Sys.getenv("OT_C2_CTR_AUS", "aus_vs_italy"), pre = "CA"),
            `North America` = list(c2 = Sys.getenv("OT_C2_CTR_NA", "usa_vs_aus"), pre = "CN"))
ext <- strsplit(Sys.getenv("OT_C2_EXTRA", ""), ",")[[1]]
for (i in seq_along(ext)) lin[[ext[i]]] <- list(c2 = ext[i], pre = sprintf("CX%d_", i))
tagp <- function(p) { k <- length(p); switch(tag_p, sidak = 1 - (1 - min(p))^k,
  simes = min(sort(p) * k / seq_len(k)), random = p[sample.int(k, 1)]) }
te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
chain <- function(x, gap) cumsum(c(1, diff(x) > gap))
lindley <- function(s) { L <- numeric(length(s)); l <- 0; for (i in seq_along(s)) { l <- max(0, l + s[i]); L[i] <- l }; L }

# --- RAD tags (lineage-independent grouping) -------------------------------------------------------------------
bp <- bp[order(match(bp$CHROM, chroms), bp$POS), ]
bp$tag <- ave(bp$POS, bp$CHROM, FUN = function(x) chain(x, tag_gap))
bp$tag <- paste(bp$CHROM, bp$tag)
ntag <- tapply(bp$tag, bp$CHROM, function(x) length(unique(x)))[chroms]

# --- null: max Lindley per chromosome on uniform tag p ---------------------------------------------------------
null <- do.call(rbind, lapply(chroms, function(ch) {
  n <- ntag[[ch]]; L <- numeric(nsim); M <- numeric(nsim)
  for (i in seq_len(n)) { L <- pmax(0, L - log10(runif(nsim)) - xi); M <- pmax(M, L) }
  data.frame(chr = ch, n_tags = n, thr99 = quantile(M, 1 - alpha), thr95 = quantile(M, 0.95), thr90 = quantile(M, 0.90), max = I(list(M)))
}))
write.table(null[, c("chr", "n_tags", "thr99", "thr95", "thr90")], file.path(O, "c2_localscore_null.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pk <- list(); tags_out <- list()
for (L in names(lin)) {
  st <- lin[[L]]$c2
  d <- data.frame(chr = bp$CHROM, pos = bp$POS, tag = bp$tag, c2 = bp[[paste0("C2_", st)]],
                  p = bp[[paste0("pemp_C2_", st)]], pod = bp[[paste0("pod999_C2_", st)]] %in% TRUE)
  d <- d[!is.na(d$p), ]
  # tag level
  tg <- do.call(rbind, lapply(split(d, factor(d$tag, levels = unique(d$tag))), function(x) { j <- which.min(x$p)
    data.frame(chr = x$chr[1], start = min(x$pos), end = max(x$pos), pos = x$pos[j], k = nrow(x), c2_max = max(x$c2),
               n_pod = sum(x$pod), p = tagp(x$p)) }))
  tg$score <- -log10(tg$p) - xi
  seg <- if (split_gap > 0) paste(tg$chr, ave(tg$start, tg$chr, FUN = function(x) chain(x, split_gap))) else tg$chr
  tg$ls <- ave(tg$score, seg, FUN = lindley)
  tags_out[[L]] <- cbind(lineage = L, tg)
  # local-score peaks: excursions whose max exceeds the chromosome threshold
  for (ch in chroms) {
    t <- tg[tg$chr == ch, ]; if (!nrow(t)) next
    ex <- cumsum(c(1, head(t$ls, -1) == 0))         # excursion id: a new one starts after each zero
    if (split_gap > 0) ex <- ex + cumsum(c(0, diff(t$start) > split_gap))   # and after a split gap
    thr <- null$thr99[null$chr == ch]; M <- null$max[[which(null$chr == ch)]]
    for (e in unique(ex)) { w <- which(ex == e); m <- w[which.max(t$ls[w])]; if (t$ls[m] <= 0) next
      if (t$ls[m] <= null$thr95[null$chr == ch]) next
      first <- w[t$ls[w] > 0][1]; idx <- first:m
      pk[[length(pk) + 1]] <- data.frame(lineage = L, criterion = "local score", chr = ch, start = t$start[first], end = t$end[m],
        n_tags = length(idx), n_snps_pod = sum(t$n_pod[idx]), c2_max = max(t$c2_max[idx]), min_p = min(t$p[idx]),
        local_score = t$ls[m], thr99 = thr, p_chr = (1 + sum(M >= t$ls[m])) / (nsim + 1), sig99 = t$ls[m] > thr) }
  }
  # stack peaks (D13 rule, genome-wide)
  c2 <- d[d$pod, ]
  for (ch in unique(c2$chr)) { x <- c2[c2$chr == ch, ]; x <- x[order(x$pos), ]
    for (cl in split(x, chain(x$pos, c2_gap))) if (nrow(cl) >= c2_stack)
      pk[[length(pk) + 1]] <- data.frame(lineage = L, criterion = "stack", chr = ch, start = min(cl$pos), end = max(cl$pos),
        n_tags = length(unique(cl$tag)), n_snps_pod = nrow(cl), c2_max = max(cl$c2), min_p = min(cl$p),
        local_score = NA, thr99 = NA, p_chr = NA, sig99 = NA) }
}
pk <- do.call(rbind, pk)
pk$core_start <- pmax(0, pk$start - pad); pk$core_end <- pk$end + pad
ovl <- function(a, b) a$lineage == b$lineage & a$chr == b$chr & a$core_end >= b$core_start & a$core_start <= b$core_end
# local-score peaks kept = sig at 95 % (all written); canonical = sig99. Stack peaks that overlap a canonical
# local-score peak are flagged and not given their own id.
pk$also_other <- sapply(seq_len(nrow(pk)), function(i) { o <- pk[-i, ]; o <- o[o$criterion != pk$criterion[i], ]
  any(ovl(o, pk[i, ])) })
pk <- pk[order(pk$lineage, match(pk$chr, chroms), pk$start), ]
pk$peak <- NA
for (L in names(lin)) { i <- which(pk$lineage == L & (pk$criterion == "local score" | !pk$also_other))
  pk$peak[i] <- sprintf("%s%02d", lin[[L]]$pre, seq_along(i)) }
pk$set <- ifelse(pk$criterion == "local score" & pk$sig99, "canonical (local score 99 %)",
          ifelse(pk$criterion == "stack" & !pk$also_other, "stack only", ifelse(pk$criterion == "stack", "stack (= a local-score peak)", "suggestive (local score 95 %)")))
# D13 overlap
pk$d13 <- sapply(seq_len(nrow(pk)), function(i) { o <- d13[ovl(d13, pk[i, ]), ]
  if (!nrow(o)) "" else paste(sprintf("%s (%s)", o$peak, o$tier), collapse = "; ") })
write.table(pk, file.path(O, "c2_peaks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
tg <- do.call(rbind, tags_out); gz <- gzfile(file.path(O, "c2_tags.tsv.gz"), "w")
write.table(tg, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)

# D13 peaks: retained or lost under C2 only
idp <- pk[!is.na(pk$peak), ]
cmp <- d13[, c("lineage", "peak", "chr", "tier", "start", "end", "c2_n", "core_start", "core_end")]
cmp$c2only_peak <- sapply(seq_len(nrow(cmp)), function(i) paste(idp$peak[ovl(idp, cmp[i, ])], collapse = ";"))
cmp$status <- ifelse(cmp$c2only_peak != "", "retained", "lost")
gain <- idp[idp$d13 == "", c("lineage", "peak", "chr", "start", "end")]
gain <- if (nrow(gain)) data.frame(lineage = gain$lineage, peak = "", chr = gain$chr, tier = "", start = gain$start, end = gain$end,
  c2_n = NA, core_start = NA, core_end = NA, c2only_peak = gain$peak, status = "new") else NULL
write.table(rbind(cmp, gain), file.path(O, "c2_vs_d13.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- genes in the cores of the identified peaks, then annotation ---------------------------------------------
out <- do.call(rbind, lapply(seq_len(nrow(idp)), function(q) { p <- idp[q, ]
  g <- genes[genes$chr == p$chr & genes$end >= p$core_start & genes$start <= p$core_end, ]; if (!nrow(g)) return(NULL)
  data.frame(lineage = p$lineage, peak = p$peak, set = p$set, d13 = p$d13, chr = g$chr, start = g$start, end = g$end, gene = g$id,
             dist_peak_kb = round(pmax(0, pmax(g$start, p$start) - pmin(g$end, p$end)) / 1e3),
             OT2_description = bh$OT2_description[match(g$id, bh$id)], ecdy_description = bh$ecdy_description[match(g$id, bh$id)],
             uniref = bh$uniref[match(g$id, bh$id)]) }))
out$te_like <- grepl(te, out$OT2_description) | grepl(te, out$ecdy_description)
desc <- paste(out$OT2_description, out$ecdy_description)
out$lit_family <- sapply(desc, function(x) paste(lit$family[sapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE))], collapse = "; "))
out$lit_family[out$te_like] <- ""
write.table(out, file.path(O, "c2_candidate_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

print(idp[, c("peak", "set", "chr", "start", "end", "n_tags", "n_snps_pod", "c2_max", "local_score", "p_chr", "d13")], row.names = FALSE)
print(table(cmp$lineage, cmp$status))
lt <- out[out$lit_family != "", c("peak", "chr", "start", "gene", "lit_family", "OT2_description")]
print(lt[!duplicated(lt$gene), ], row.names = FALSE)
message(sprintf("%d identified peaks; %d genes (%d with a literature family)", nrow(idp), length(unique(out$gene)), length(unique(lt$gene))))
message("c2_peaks.R completed successfully")
