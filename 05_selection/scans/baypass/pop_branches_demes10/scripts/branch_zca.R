# branch_zca.R  Per-population decomposition of the BayPass XtX on demes10 (Italy split in its two RADpainter clusters; D15) (ZCA whitening), to ask which branch carries
# a C2 signal. For each SNP i: p~_ij = (alpha_ij - pi_i) / sqrt(pi_i (1 - pi_i)) from the posterior means, z_i = W p~_i
# with W = Omega^-1/2 symmetric (eigenvectors), so sum_j z_ij^2 ~ XtX_i. z_ij is the whitened coordinate closest to deme
# j; ZCA is a symmetric convention, not a unique attribution (z_j still carries some of the demes j covaries with).
# Statistics (E[z^2]; in the C2_<k> format of c2_usa_contrasts.R so c2_peaks/c2_panel/c2_zooms read them unchanged):
#   zca_<deme> = z^2 of each invasive deme (ausW, ausE, ausC, fl, usae, mw); zca_aus / zca_usa = sum over its 3 demes.
# Null (canonical, 2026-10-22): genomic empirical p, the rank of each statistic among the real SNPs of its compartment
# (autosomes for autosomes and chr5, X for X); "pod99"/"pod999" columns = genomic 99/99.9 % quantiles. Same rule for every
# deme and country. The POD null (same transform on the POD runs, their own Omega) is kept as podnull_p_<k>: its tails
# are heavier than the data in the USA demes (p < 0.05 at 0.54-0.77x of expected), and transforming the PODs with the
# canonical Omega overshoots (1.2-1.7x), so it is not used for the calls.
# Compartments as the canonical view: autosomes under the auto Omega, chr5 under the auto Omega and auto PODs, X own.
# Also writes the signed z of the 10 demes (z_<pop>, allele 1 of BayPass) for the branch synthesis figure.
# Inputs:  zz_exploratory/deme_sets/demes10/files/{snps.tsv, pops.txt, baypass_snps.tsv.gz, out/}
# Output:  pop_branches/files/baypass_snps_zca.tsv.gz
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_zca.R

suppressPackageStartupMessages(library(data.table))
D <- "05_selection/scans/baypass/zz_exploratory/deme_sets/demes10/files"; O <- "05_selection/scans/baypass/pop_branches_demes10/files"
pops <- c("spain", "france", "italyA", "italyB", "ausW", "ausE", "ausC", "fl", "usae", "mw")
stopifnot(length(readLines(file.path(D, "pops.txt"))) == length(pops))
stat <- list(zca_ausW = 5, zca_ausE = 6, zca_ausC = 7, zca_fl = 8, zca_usae = 9, zca_mw = 10, zca_aus = 5:7, zca_usa = 8:10)
emp_p <- function(x, null) { null <- sort(null[!is.na(null)]); M <- length(null)
  (1 + M - findInterval(x, null, left.open = TRUE)) / (M + 1) }
# BayPass gives the posterior mean and SD of the Cholesky-standardized frequencies (M_Pstd = L^-1 p~, Omega = L L');
# R = Omega^-1/2 L is orthogonal, so z = R Pstd and E[z] = R M_Pstd exactly. E[z_j^2] = E[z_j]^2 + sum_k R_jk^2 SD_k^2
# ignores the posterior covariances between demes; its sum over demes is exactly the BayPass XtX (checked: r = 1).
# The plug-in from the posterior means of alpha alone shrinks z^2 to ~0.3 and correlates only 0.70 with XtX.
rot <- function(om) { om <- as.matrix(read.table(file.path(D, "out", om))); e <- eigen(om, symmetric = TRUE)
  e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) %*% t(chol(om)) }
zca <- function(run, om) {   # signed E[z] and E[z^2] (SNP x 9) and BayPass XtX of one run
  pij <- fread(file.path(D, "out", paste0(run, "_summary_pij.out")), select = c("POP", "MRK", "M_Pstd", "SD_Pstd"))
  px <- fread(file.path(D, "out", paste0(run, "_summary_pi_xtx.out")), select = c("MRK", "M_XtX"))
  m <- function(v) as.matrix(dcast(pij, MRK ~ POP, value.var = v)[match(px$MRK, MRK), -1])
  R <- rot(om); Z <- m("M_Pstd") %*% t(R); Z2 <- Z^2 + m("SD_Pstd")^2 %*% t(R^2)
  colnames(Z) <- colnames(Z2) <- paste0("z_", pops); list(MRK = px$MRK, Z = Z, Z2 = Z2, xtx = px$M_XtX) }
st <- function(Z2) sapply(stat, function(j) rowSums(Z2[, j, drop = FALSE]))

pod <- lapply(c(auto = "auto", X = "X"), function(cp) zca(paste0("pod_", cp), paste0("pod_", cp, "_mat_omega.out")))
pnull <- lapply(pod, function(p) st(p$Z2))
for (cp in names(pod)) message(sprintf("PODs %s: mean z^2 per deme %s | sum z^2 vs XtX r = %.4f", cp,
  paste(sprintf("%.2f", colMeans(pod[[cp]]$Z2)), collapse = " "), cor(rowSums(pod[[cp]]$Z2), pod[[cp]]$xtx)))

s <- fread(file.path(D, "snps.tsv"))
runs <- rbind(data.table(comp = "auto", chunk = sort(unique(s[comp == "auto"]$chunk)))[, run := paste0("full_auto_c", chunk)],
              data.table(comp = "chr5", chunk = 1, run = "full_chr5_omauto"), data.table(comp = "X", chunk = 1, run = "full_X"))
obs <- rbindlist(lapply(seq_len(nrow(runs)), function(i) { r <- runs[i]; om <- if (r$comp == "X") "X" else "auto"
  v <- zca(r$run, paste0("omega_", om, "_s1_mat_omega.out")); ss <- s[comp == r$comp & (comp != "auto" | chunk == r$chunk)]
  ss <- ss[match(v$MRK, ss$idx), .(CHROM, POS, comp)]
  ss[, (colnames(v$Z)) := as.data.table(v$Z)]; ss[, `:=`(xtx_bp = v$xtx, xtx_zca = rowSums(v$Z2))]
  x <- st(v$Z2)
  for (k in names(stat)) { set(ss, j = paste0("C2_", k), value = x[, k]); set(ss, j = paste0("podnull_p_", k), value = emp_p(x[, k], pnull[[om]][, k])) }
  ss }))
obs[, nullg := ifelse(comp == "X", "X", "auto")]
for (k in names(stat)) { x <- obs[[paste0("C2_", k)]]; p <- q99 <- q999 <- rep(NA_real_, length(x))
  for (g in c("auto", "X")) { i <- obs$nullg == g; nl <- x[obs$comp == g]   # chr5 ranked against the autosomes
    p[i] <- emp_p(x[i], nl); q <- quantile(nl, c(0.99, 0.999)); q99[i] <- q[1]; q999[i] <- q[2] }
  set(obs, j = paste0("pemp_C2_", k), value = p); set(obs, j = paste0("pod99_C2_", k), value = x > q99); set(obs, j = paste0("pod999_C2_", k), value = x > q999)
  message(sprintf("%-9s POD-null p < 0.05: %.2fx of expected", k, mean(obs[[paste0("podnull_p_", k)]] < 0.05) / 0.05)) }
obs[, nullg := NULL]
message(sprintf("observed: sum z^2 vs BayPass XtX r = %.4f (auto) %.4f (X)", cor(obs[comp != "X"]$xtx_zca, obs[comp != "X"]$xtx_bp),
                cor(obs[comp == "X"]$xtx_zca, obs[comp == "X"]$xtx_bp)))
bp <- fread(file.path(D, "baypass_snps.tsv.gz"))[!(comp == "chr5" & omega == "chr5")]
out <- merge(bp, obs, by = c("CHROM", "POS", "comp"), all.x = TRUE, sort = FALSE)
message(sprintf("%d SNPs, %d without z", nrow(out), sum(is.na(out$z_italyA))))
for (k in names(stat)) message(sprintf("%-9s SNPs > genomic 99.9 %%: %4d (excess %.1fx)", k, sum(out[[paste0("pod999_C2_", k)]], na.rm = TRUE),
                                      mean(out[[paste0("pod999_C2_", k)]], na.rm = TRUE) / 0.001))
for (k in c("aus", "usa")) message(sprintf("zca_%s vs C2 %s_vs_all: Spearman %.3f", k, k,
  cor(out[[paste0("C2_zca_", k)]], out[[paste0("C2_", k, "_vs_all")]], method = "spearman", use = "complete.obs")))
fwrite(out, file.path(O, "baypass_snps_zca.tsv.gz"), sep = "\t")
message("branch_zca.R completed successfully")
