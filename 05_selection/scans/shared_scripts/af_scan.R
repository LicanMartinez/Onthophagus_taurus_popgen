# af_scan.R  Allele-frequency tracks on the harmonized grid: Fst (every country
# pair), PBS (Italy / Australia / North America), pi and Tajima's D per country,
# each with a bootstrap p (D8, 05_selection/scans/README.md).
#
# Sites: mac1 R95 (no maf filter -- keeps the rare tail pi and D need; the same
# sites SweepFinder2 reads). Counts per country from allele_counts.sh; the X from
# x_hap_ac.tsv (haploid males: 1 copy per male, 2 per female; D6) -- so Fst, PBS,
# pi and D treat the X exactly as the CLR does.
#   Fst  Hudson (Bhatia et al. 2013), window = ratio of Gaussian-weighted sums
#   PBS  from the windowed Fst of Italy~Australia, Italy~USA, Australia~USA
#   pi   per site n/(n-1) 2p(1-p), Gaussian-weighted mean over sites
#   D    Tajima's D over the sites in the fixed window (centre +/- 2 sigma):
#        D is not a mean of per-site values, so it cannot be kernel-weighted
# Bootstrap: null windows keep a real window's layout, values from random sites of
# the same compartment (autosomes / X); one set of random sites for all statistics.
#
# OT_UNIT=gene: one window per gene model -- Gaussian weight on the distance to the
# gene body (0 inside), cut at 3 sigma; D over body +/- 2 sigma (D8-genes).
# Env:     OT_SIGMA (kb; 10|25|50|100), OT_REPEAT_MASK (default low_complexity), OT_UNIT
# Inputs:  00_shared.../03_furtherProcessing/allele_counts/<pop>/{all_sites_ac,x_hap_ac}.tsv
#          00_shared.../03_furtherProcessing/repeat_mask/snp_repeat_flags_mac1.tsv
# Outputs: shared_files/windows/af_windows_<var_tag>.rds  (var_tag = sigma50, or sigma50_maskNone, ...)
#            long: metric (fst|pbs|pi|D), group (pair or population), chr, position,
#            value, n_sites, p (bootstrap, one-sided), padj (BY within metric x group)

source("05_selection/scans/shared_scripts/scan_config.R")   # light: CCAD-safe
source("05_selection/scans/shared_scripts/window_kernel.R")
suppressPackageStartupMessages(library(Matrix))
D <- scan_dir("shared_files", "windows")
t0 <- Sys.time()

pops <- c("Spain", "France", "Italy", "Australia", "USA")
pairs <- combn(pops, 2, simplify = FALSE)
pair_name <- function(a, b) paste(sort(c(a, b)), collapse = "~")   # matches legacy "Australia~Italy"

# --- sites x populations ------------------------------------------------------------
ac <- lapply(setNames(pops, pops), read_ac)
key <- function(d) paste(d$CHROM, d$POS)
common <- Reduce(intersect, lapply(ac, key))
sites <- ac[[1]][match(common, key(ac[[1]])), c("CHROM", "POS")]
sites <- sites[order(match(sites$CHROM, scan_chroms), sites$POS), ]
keep <- repeat_keep(data.frame(CHROM = sites$CHROM, position = sites$POS), "mac1")
sites <- sites[keep, ]; k <- key(sites)
A <- sapply(ac, function(d) d$AC[match(k, key(d))]); N <- sapply(ac, function(d) d$AN[match(k, key(d))])
mk <- mac_keep(A, N)
sites <- sites[mk, ]; A <- A[mk, ]; N <- N[mk, ]
message(sprintf("%d sites (%d repeat-masked, %d with global mac < %d), sigma %g kb, step %g kb",
                nrow(sites), sum(!keep), sum(!mk), params$scan_mac, scan_sigma, scan_step_bp / 1000))
P <- A / N; P[N < 2] <- NA
site_cmp <- compartment(sites$CHROM)

# --- grid and weight matrices --------------------------------------------------------
grid <- scan_grid()
Wg <- grid_matrix(grid, sites, 3 * scan_sig_bp, gaussian = TRUE)    # Fst, PBS, pi
Wf <- grid_matrix(grid, sites, scan_fix_bp, gaussian = FALSE)       # Tajima's D
win_cmp <- compartment(grid$chr)
nl_g <- null_layouts(Wg, site_cmp, win_cmp, params$scan_n_null, seed = 1)
nl_f <- null_layouts(Wf, site_cmp, win_cmp, params$scan_n_null, seed = 2)

z <- function(v) { v[is.na(v)] <- 0; v }
wsum <- function(W, v) as.vector(W %*% z(v))
cnt  <- function(W, v) as.vector((W != 0) %*% as.numeric(!is.na(v)))

# Tajima's D from per-window sums: S segregating sites, PI = sum of per-site pi,
# n = mean sample size of the window's sites (rounded).
tajima <- function(S, PI, n) {
  n <- pmax(round(n), 2); nmax <- max(n, na.rm = TRUE)
  a1t <- cumsum(c(0, 1 / seq_len(nmax))); a2t <- cumsum(c(0, 1 / seq_len(nmax)^2))
  a1 <- a1t[n]; a2 <- a2t[n]                                  # sum_{i=1}^{n-1}
  b1 <- (n + 1) / (3 * (n - 1)); b2 <- 2 * (n^2 + n + 3) / (9 * n * (n - 1))
  c1 <- b1 - 1 / a1; c2 <- b2 - (n + 2) / (a1 * n) + a2 / a1^2
  e1 <- c1 / a1; e2 <- c2 / (a1^2 + a2)
  ifelse(S > 0, (PI - S / a1) / sqrt(e1 * S + e2 * S * (S - 1)), NA)
}

out <- list()
# p = normal tail of the n-bin bootstrap null (main); p_emp = empirical (floored)
add <- function(metric, group, value, n, null, nl, dirn) {
  value[n < params$scan_min_sites] <- NA
  p  <- boot_p(value, n, win_cmp, null, nl$n, nl$cmp, dirn, "z")
  pe <- boot_p(value, n, win_cmp, null, nl$n, nl$cmp, dirn, "emp")
  out[[length(out) + 1]] <<- data.frame(metric = metric, group = group, chr = grid$chr,
                                        position = grid$position, value = value, n_sites = n,
                                        p = p, padj = padj_by(p), p_emp = pe)
}

# --- Fst (Hudson), every pair -------------------------------------------------------
fst_obs <- list(); fst_null <- list()
for (pr in pairs) {
  a <- pr[1]; b <- pr[2]; nm <- pair_name(a, b)
  p1 <- P[, a]; p2 <- P[, b]; n1 <- N[, a]; n2 <- N[, b]
  num <- (p1 - p2)^2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
  den <- p1 * (1 - p2) + p2 * (1 - p1)
  den[!is.na(den) & den == 0] <- NA; num[is.na(den)] <- NA
  fst_obs[[nm]]  <- wsum(Wg, num) / wsum(Wg, den)
  fst_null[[nm]] <- wsum(nl_g$W, num) / wsum(nl_g$W, den)
  n <- cnt(Wg, den)
  add("fst", nm, fst_obs[[nm]], n, fst_null[[nm]], nl_g, "high")
}

# --- PBS (no clamp, D1) -----------------------------------------------------------------
pbs <- function(f) {
  T_ia <- -log(1 - f[["Australia~Italy"]]); T_iu <- -log(1 - f[["Italy~USA"]]); T_au <- -log(1 - f[["Australia~USA"]])
  list(Italy = (T_ia + T_iu - T_au) / 2, Australia = (T_ia + T_au - T_iu) / 2,
       `North America` = (T_au + T_iu - T_ia) / 2)
}
po <- pbs(fst_obs); pn <- pbs(fst_null)
n_pbs <- cnt(Wg, P[, "Italy"] + P[, "Australia"] + P[, "USA"])
for (g in names(po))
  add("pbs", g, po[[g]], n_pbs, pn[[g]], nl_g, "high")

# --- pi and Tajima's D per country ---------------------------------------------------------
for (pp in pops) {
  p <- P[, pp]; n <- N[, pp]
  pis <- n / (n - 1) * 2 * p * (1 - p)
  valid <- as.numeric(!is.na(pis))
  pi_obs <- wsum(Wg, pis) / as.vector(Wg %*% valid)
  pi_nul <- wsum(nl_g$W, pis) / as.vector(nl_g$W %*% valid)
  npi <- cnt(Wg, pis)
  add("pi", pp, pi_obs, npi, pi_nul, nl_g, "low")

  seg <- ifelse(is.na(p), NA, as.numeric(p > 0 & p < 1))
  dwin <- function(W) tajima(wsum(W, seg), wsum(W, pis), wsum(W, n * valid) / as.vector(W %*% valid))
  d_obs <- dwin(Wf); d_nul <- dwin(nl_f$W)
  nd <- cnt(Wf, pis)
  add("D", pp, d_obs, nd, d_nul, nl_f, "low")
}

af <- do.call(rbind, out)
af$cmp <- compartment(af$chr)
attr(af, "params") <- list(sigma_kb = scan_sigma, step_bp = scan_step_bp, fixed_radius_bp = scan_fix_bp,
                           repeat_mask = repeat_mask, n_null = params$scan_n_null, n_sites = nrow(sites))
saveRDS(af, file.path(D, paste0("af_windows_", var_tag, ".rds")))

sm <- af %>% dplyr::filter(!is.na(value)) %>% dplyr::group_by(metric, group) %>%
  dplyr::summarise(windows = dplyr::n(), median_sites = median(n_sites),
                   sig_fdr05 = sum(padj < 0.05, na.rm = TRUE), .groups = "drop")
write.table(sm, file.path(D, paste0("af_summary_", var_tag, ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
print(as.data.frame(sm))
message(sprintf("Done in %.1f min -> %s", as.numeric(difftime(Sys.time(), t0, units = "mins")), D))
