# branch_robustness.R  Robustness of the ZCA branch peaks (A1-A5, A4b, N1-N7; windows of branch_windows.R) to the
# analytical choices and to the grouping of samples (Table S7). Each variant recomputes the branch statistic and/or its
# RAD-tag local score and reports, for every canonical window, the maximum local score inside it and its support
# (percentile in that chromosome's null of the maximum; >= 99 / 95 / 90 % = tier).
#   Analytical (on the canonical demes10 ZCA, files/baypass_snps_zca.tsv.gz; D15):
#     xi15, xi2   local-score threshold xi = 1.5, 2 (canonical 1)
#     simes       tag p by Simes instead of the Sidak-corrected smallest p
#     random      one random SNP per tag (seeded)
#   Grouping (ZCA recomputed from each set's BayPass core runs, zz_exploratory/deme_sets/<set>/files/out, Omega seed 1;
#   branch = sum of E[z^2] over the populations of the range; same genomic empirical p by compartment as branch_zca.R):
#     demes9      Italy pooled (the earlier canonical grouping, pop_branches/)
#     demes9b     Italy split; Australia as East vs West+Canberra
#     demes7u     as demes9b with North America pooled
#     countries5  one population per country
# The local-score machinery repeats c2_peaks.R (1 kb tags, Sidak, Lindley, 2,000 uniform simulations per chromosome).
# Inputs:  files/baypass_snps_zca.tsv.gz ; files/c2only/c2_windows_objective.tsv ; deme_sets/<set>/files/{snps.tsv, out/}
# Outputs: files/c2only/branch_robustness.tsv (long) ; files/c2only/branch_robustness_wide.tsv (Table S7)
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_robustness.R

suppressPackageStartupMessages(library(data.table))
B <- "05_selection/scans/baypass/pop_branches_demes10"; DS <- "05_selection/scans/baypass/zz_exploratory/deme_sets"
set.seed(20261022); nsim <- 2000
win <- fread(file.path(B, "files/c2only/c2_windows_objective.tsv"))
win[, range := ifelse(lineage == "zca_aus", "aus", "usa")]
emp_p <- function(x, null) { null <- sort(null[!is.na(null)]); M <- length(null)
  (1 + M - findInterval(x, null, left.open = TRUE)) / (M + 1) }
lindley <- function(s) { L <- numeric(length(s)); l <- 0; for (i in seq_along(s)) { l <- max(0, l + s[i]); L[i] <- l }; L }

# --- per-SNP p -> RAD tags -> local score -> support inside each window -----------------------------------------
null_max <- function(nt, xi) { M <- L <- numeric(nsim); for (i in seq_len(nt)) { L <- pmax(0, L - log10(runif(nsim)) - xi); M <- pmax(M, L) }; M }
score_windows <- function(d, xi = 1, tagp = "sidak") {   # d: CHROM, POS, p_aus, p_usa
  d <- d[order(CHROM, POS)]
  d[, tag := paste(CHROM, cumsum(c(TRUE, diff(POS) > 1e3))), by = CHROM]
  nt <- d[, .(n = uniqueN(tag)), by = CHROM]
  nl <- setNames(lapply(nt$n, null_max, xi = xi), nt$CHROM)
  rbindlist(lapply(c("aus", "usa"), function(r) {
    x <- d[!is.na(get(paste0("p_", r))), .(CHROM, POS, tag, p = get(paste0("p_", r)))]
    t <- switch(tagp,
      sidak = x[, .(pos = POS[which.min(p)], p = 1 - (1 - min(p))^.N), by = .(CHROM, tag)],
      simes = x[, .(pos = POS[which.min(p)], p = min(sort(p) * .N / seq_len(.N))), by = .(CHROM, tag)],
      random = x[, { i <- if (.N == 1) 1L else sample.int(.N, 1L); .(pos = POS[i], p = p[i]) }, by = .(CHROM, tag)])
    t <- t[order(CHROM, pos)][, ls := lindley(-log10(p) - xi), by = CHROM]
    w <- win[range == r]
    rbindlist(lapply(seq_len(nrow(w)), function(i) { tt <- t[CHROM == w$chr[i] & pos >= w$start[i] & pos <= w$end[i]]
      m <- if (nrow(tt)) max(tt$ls) else 0
      data.table(peak = w$peak[i], local_score = round(m, 2), support = round(100 * mean(nl[[w$chr[i]]] < m), 1)) }))
  }))
}

# --- canonical demes10 and analytical variants ------------------------------------------------------------------------
z9 <- fread(file.path(B, "files/baypass_snps_zca.tsv.gz"), select = c("CHROM", "POS", "pemp_C2_zca_aus", "pemp_C2_zca_usa"))
setnames(z9, c("pemp_C2_zca_aus", "pemp_C2_zca_usa"), c("p_aus", "p_usa"))
res <- list()
res$canonical <- score_windows(z9)
res$xi15 <- score_windows(z9, xi = 1.5); res$xi2 <- score_windows(z9, xi = 2)
res$simes <- score_windows(z9, tagp = "simes"); res$random <- score_windows(z9, tagp = "random")
message("analytical variants done")

# --- ZCA on the other deme sets (as branch_zca.R) ------------------------------------------------------------------
sets <- list(demes9 = list(aus = 4:6, usa = 7:9), demes9b = list(aus = 5:6, usa = 7:9),
             demes7u = list(aus = 5:6, usa = 7), countries5 = list(aus = 4, usa = 5))
for (sn in names(sets)) {
  D <- if (sn == "demes9") "05_selection/scans/baypass/pop_contrasts/files" else file.path(DS, sn, "files")
  rot <- function(om) { f <- file.path(D, om); if (!file.exists(f)) f <- file.path(D, "out", om); om <- as.matrix(read.table(f)); e <- eigen(om, symmetric = TRUE)
    e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) %*% t(chol(om)) }
  zr <- function(run, om) { pij <- fread(file.path(D, "out", paste0(run, "_summary_pij.out")), select = c("POP", "MRK", "M_Pstd", "SD_Pstd"))
    m <- function(v) as.matrix(dcast(pij, MRK ~ POP, value.var = v)[, -1])
    mrk <- sort(unique(pij$MRK)); R <- rot(om); Z <- m("M_Pstd") %*% t(R); Z2 <- Z^2 + m("SD_Pstd")^2 %*% t(R^2)
    list(MRK = mrk, Z2 = Z2) }
  s <- fread(file.path(D, "snps.tsv"))
  runs <- rbind(data.table(comp = "auto", chunk = sort(unique(s[comp == "auto"]$chunk)))[, run := paste0("full_auto_c", chunk)],
                data.table(comp = "chr5", chunk = 1, run = "full_chr5_omauto"), data.table(comp = "X", chunk = 1, run = "full_X"))
  obs <- rbindlist(lapply(seq_len(nrow(runs)), function(i) { r <- runs[i]
    v <- zr(r$run, paste0("omega_", if (r$comp == "X") "X" else "auto", "_s1_mat_omega.out"))
    ss <- s[comp == r$comp & (comp != "auto" | chunk == r$chunk)][match(v$MRK, idx), .(CHROM, POS, comp)]
    ss[, `:=`(s_aus = rowSums(v$Z2[, sets[[sn]]$aus, drop = FALSE]), s_usa = rowSums(v$Z2[, sets[[sn]]$usa, drop = FALSE]))]; ss }))
  for (r in c("aus", "usa")) { x <- obs[[paste0("s_", r)]]; p <- rep(NA_real_, length(x))
    for (g in c("auto", "X")) { i <- if (g == "X") obs$comp == "X" else obs$comp != "X"
      p[i] <- emp_p(x[i], x[obs$comp == g]) }   # chr5 ranked against the autosomes, as branch_zca.R
    set(obs, j = paste0("p_", r), value = p) }
  res[[sn]] <- score_windows(obs[, .(CHROM, POS, p_aus, p_usa)])
  message(sn, " done (", nrow(obs), " SNPs)")
}

out <- rbindlist(lapply(names(res), function(v) res[[v]][, variant := v]))
out[, tier := fifelse(support >= 99, "99 %", fifelse(support >= 95, "95 %", fifelse(support >= 90, "90 %", "–")))]
fwrite(out, file.path(B, "files/c2only/branch_robustness.tsv"), sep = "\t")
w <- dcast(out, peak ~ variant, value.var = "tier")[, c("peak", names(res)), with = FALSE]
fwrite(w, file.path(B, "files/c2only/branch_robustness_wide.tsv"), sep = "\t")
print(w)
message("branch_robustness.R completed successfully")
