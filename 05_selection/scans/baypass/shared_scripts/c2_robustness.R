# c2_robustness.R  Robustness of the C2-only peak set (c2_peaks.R) to its choices. Each variant re-runs c2_peaks.R
# with one change and is compared with the canonical set (pop_contrasts/files/c2only/c2_peaks.tsv, local-score peaks only):
#   xi15, xi2         local-score threshold xi = 1.5, 2 (canonical 1)
#   simes, random     tag p by Simes, or one random SNP per tag (canonical Sidak of the smallest p)
#   countries5        the five-population BayPass run (canonical demes9)
#   vs_native         contrasts against all natives: Australia vs Spain+France+Italy, USA vs natives
#                     (canonical = ABC source: Australia vs Italy, USA vs Australia)
# Outputs: pop_contrasts/files/c2only/robustness/<variant>/ (c2_peaks.R outputs; countries5 -> countries5/files/c2only/) ;
#          pop_contrasts/files/c2only/c2_robustness.tsv (per canonical/suggestive reference peak x variant: recovered?, local score,
#          p_chr, sig99) ; pop_contrasts/files/c2only/c2_robustness_new.tsv (variant peaks with no reference peak)
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_robustness.R

source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
F <- bp_dir("demes9", "files/c2only")
vdir <- function(v) if (v == "countries5") bp_dir("countries5", "files/c2only") else file.path(F, "robustness", v); scr <- "05_selection/scans/baypass/shared_scripts/c2_peaks.R"
variants <- list(xi15 = c(OT_LS_XI = "1.5"), xi2 = c(OT_LS_XI = "2"), simes = c(OT_TAG_P = "simes"),
                 random = c(OT_TAG_P = "random"), countries5 = c(OT_C2_SET = "countries5"),
                 vs_native = c(OT_C2_CTR_AUS = "aus_vs_native", OT_C2_CTR_NA = "usa_vs_native"))
for (v in names(variants)) {
  if (file.exists(file.path(vdir(v), "c2_peaks.tsv"))) { message(v, ": cached"); next }
  e <- c(variants[[v]], OT_C2_RUN = v)
  message(v); do.call(Sys.setenv, as.list(e)); st <- system2("Rscript", scr, stdout = FALSE)
  Sys.unsetenv(names(e))   # system2(env=) does not work on Windows
  if (st != 0) stop(v, " failed")
}
rd <- function(f) { x <- read.delim(f, colClasses = c(chr = "character")); x[x$criterion == "local score", ] }
ref <- rd(file.path(F, "c2_peaks.tsv"))
ovl <- function(a, b) a$lineage == b$lineage & a$chr == b$chr & a$core_end >= b$core_start & a$core_start <= b$core_end
out <- list(); new <- list()
for (v in c("canonical", names(variants))) {
  x <- if (v == "canonical") ref else rd(file.path(vdir(v), "c2_peaks.tsv"))
  for (i in seq_len(nrow(ref))) { o <- x[ovl(x, ref[i, ]), ]; o <- o[order(-o$local_score), ][1, ]
    out[[length(out) + 1]] <- data.frame(peak = ref$peak[i], lineage = ref$lineage[i], ref_set = ref$set[i],
      locus = sprintf("%s:%.2f", ref$chr[i], ref$start[i] / 1e6), variant = v,
      local_score = round(o$local_score, 2), p_chr = signif(o$p_chr, 2), sig99 = o$sig99 %in% TRUE,
      status = if (is.na(o$local_score)) "absent" else if (o$sig99) "99 %" else "95 %") }
  if (v != "canonical") { n <- x[!sapply(seq_len(nrow(x)), function(j) any(ovl(ref, x[j, ]))), ]
    if (nrow(n)) new[[v]] <- data.frame(variant = v, n[, c("lineage", "chr", "start", "end", "local_score", "p_chr", "sig99")]) }
}
out <- do.call(rbind, out); new <- do.call(rbind, new)
write.table(out, file.path(F, "c2_robustness.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(new, file.path(F, "c2_robustness_new.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
w <- reshape(out[, c("peak", "locus", "variant", "status")], idvar = c("peak", "locus"), timevar = "variant", direction = "wide")
names(w) <- sub("status\\.", "", names(w)); print(w, row.names = FALSE)
if (!is.null(new)) print(new, row.names = FALSE)
message("c2_robustness.R completed successfully")
