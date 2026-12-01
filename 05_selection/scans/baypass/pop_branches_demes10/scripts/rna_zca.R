# rna_zca.R  The ZCA decomposition of branch_zca.R on the RNA-seq SNPs (PRJNA594858; IT, WA, NC; own 3 x 3 Omega,
# pop_contrasts_rnaseq_snps), and their use at the country-level ZCA peaks of the RAD scan.
# Per SNP: E[z] = R M_Pstd, E[z_j^2] = E[z_j]^2 + sum_k R_jk^2 SD_k^2 (R = Omega^-1/2 L), genomic empirical p of E[z^2]
# per population (rank among all RNA SNPs). WA stands for Australia (zca_aus), NC for USA (zca_usa).
# Then, for every gene inside the core of a ZCA country peak (files/c2only/c2_peaks.tsv, local score 95/99 %): its RNA
# SNPs and their focal-population E[z^2] p; "contributing" = p < 0.01 (top 1 % of the RNA genome), "strong" = p < 0.001
# (the red SNPs of the zoom track; with p < 0.01 almost any gene with many SNPs has one).
# Inputs:  pop_contrasts_rnaseq_snps/files/{chunks.tsv, out/full_c*_summary_{pij,pi_xtx}.out, out/omega_auto_s1_mat_omega.out}
#          scans/shared_files/genes/genes.tsv ; files/c2only/c2_peaks.tsv
# Outputs: files/rna_zca_snps.tsv.gz ; files/rna_zca_peak_genes.tsv (per gene) ; files/rna_zca_zoom.tsv (OT_ZOOM_RNA)
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/rna_zca.R

suppressPackageStartupMessages(library(data.table))
R0 <- "05_selection/scans/baypass/pop_contrasts_rnaseq_snps/files"; B <- "05_selection/scans/baypass/pop_branches_demes10/files"
pops <- c("IT", "WA", "NC"); foc <- c(zca_aus = "WA", zca_usa = "NC"); thr_p <- 0.01; thr_s <- 0.001
emp_p <- function(x, null) { null <- sort(null[!is.na(null)]); M <- length(null)
  (1 + M - findInterval(x, null, left.open = TRUE)) / (M + 1) }
om <- as.matrix(read.table(file.path(R0, "out/omega_auto_s1_mat_omega.out"))); e <- eigen(om, symmetric = TRUE)
R <- e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) %*% t(chol(om))
ck <- fread(file.path(R0, "chunks.tsv"))
z <- rbindlist(lapply(sort(unique(ck$chunk)), function(c) {
  pij <- fread(file.path(R0, "out", sprintf("full_c%d_summary_pij.out", c)), select = c("POP", "MRK", "M_Pstd", "SD_Pstd"))
  xt <- fread(file.path(R0, "out", sprintf("full_c%d_summary_pi_xtx.out", c)), select = c("MRK", "M_XtX"))
  m <- function(v) as.matrix(dcast(pij, MRK ~ POP, value.var = v)[match(xt$MRK, MRK), -1])
  Z <- m("M_Pstd") %*% t(R); Z2 <- Z^2 + m("SD_Pstd")^2 %*% t(R^2)
  ss <- ck[chunk == c][match(xt$MRK, idx), .(CHROM, POS)]
  ss[, paste0("z_", pops) := as.data.table(Z)]; ss[, paste0("z2_", pops) := as.data.table(Z2)]; ss[, xtx := xt$M_XtX]; ss }))
message(sprintf("%d RNA SNPs; sum E[z^2] vs XtX r = %.4f; mean E[z^2] %s", nrow(z), cor(rowSums(z[, paste0("z2_", pops), with = FALSE]), z$xtx),
                paste(sprintf("%.2f", colMeans(z[, paste0("z2_", pops), with = FALSE])), collapse = " ")))
for (p in pops) set(z, j = paste0("p_", p), value = emp_p(z[[paste0("z2_", p)]], z[[paste0("z2_", p)]]))
fwrite(z, file.path(B, "rna_zca_snps.tsv.gz"), sep = "\t")

genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
genes[, desc := bh$OT2_description[match(id, bh$id)]]
pk <- fread(file.path(B, "c2only/c2_peaks.tsv"), colClasses = c(chr = "character"))[lineage %in% names(foc) & criterion == "local score"]
ze <- file.path(B, "c2only/zoom_extra.tsv")   # extra windows inside an excursion (KICSTOR across the chr7 centromere)
if (file.exists(ze)) pk <- rbind(pk, fread(ze, colClasses = c(chr = "character"))[, .(lineage, peak, chr, start, end, core_start = start, core_end = end, sig99 = TRUE)], fill = TRUE)
setkey(genes, chr, start, end)
res <- rbindlist(lapply(seq_len(nrow(pk)), function(i) { p <- pk[i]; f <- foc[[p$lineage]]
  g <- genes[chr == p$chr & end >= p$core_start & start <= p$core_end]
  rbindlist(lapply(seq_len(nrow(g)), function(j) { x <- z[CHROM == g$chr[j] & POS >= g$start[j] & POS <= g$end[j]]
    pf <- x[[paste0("p_", f)]]; top <- if (nrow(x)) which.min(pf) else integer(0)
    data.table(lineage = p$lineage, peak = p$peak, sig99 = p$sig99, focal = f, chr = g$chr[j], gene = g$id[j], start = g$start[j], end = g$end[j],
               desc = g$desc[j], n_rna_snps = nrow(x), n_contrib = sum(pf < thr_p), n_strong = sum(pf < thr_s),
               min_p_focal = if (nrow(x)) min(pf) else NA_real_, top_pos = if (nrow(x)) x$POS[top] else NA_integer_,
               top_z_focal = if (nrow(x)) round(x[[paste0("z_", f)]][top], 2) else NA_real_,
               strong_pos = paste(x$POS[pf < thr_s], collapse = ";")) })) }))
fwrite(res, file.path(B, "rna_zca_peak_genes.tsv"), sep = "\t")
# zoom track: every RNA SNP inside a peak window, with the focal p and the gene it falls in
zm <- rbindlist(lapply(seq_len(nrow(pk)), function(i) { p <- pk[i]; f <- foc[[p$lineage]]; ctr <- (p$core_start + p$core_end) / 2
  x <- z[CHROM == p$chr & abs(POS - ctr) <= 0.6e6]
  if (!nrow(x)) return(NULL)
  gi <- genes[chr == p$chr][, .(id, start, end)]
  g <- sapply(x$POS, function(q) { k <- which(gi$start <= q & gi$end >= q); if (length(k)) gi$id[k[1]] else "" })
  data.table(lineage = p$lineage, chr = p$chr, pos = x$POS, p = x[[paste0("p_", f)]], z = x[[paste0("z_", f)]], gene = g) }))
zm <- unique(zm)[, sig := p < thr_s]
fwrite(zm, file.path(B, "rna_zca_zoom.tsv"), sep = "\t")
print(res[n_strong > 0, .(peak, focal, gene, desc = substr(desc, 1, 45), n_rna_snps, n_contrib, n_strong, min_p_focal, top_z_focal)])
message(sprintf("%d genes in %d peaks, %d with RNA SNPs, %d with SNPs at p < 0.01, %d at p < 0.001", nrow(res), nrow(pk), sum(res$n_rna_snps > 0), sum(res$n_contrib > 0), sum(res$n_strong > 0)))
message("rna_zca.R completed successfully")
