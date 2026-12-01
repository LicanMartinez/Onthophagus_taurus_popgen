# bootstrap_ci_helpers.R  Block-bootstrap CIs that reproduce snpR's weighted estimators.
# Sourced by summary_stats_ci.R (countries, Table 1) and summary_stats_demes.R (demes, Table 2).
# Needs params$n_boots and params$seed_boot (project_tools/config.R).
#
# THE RULE THAT MAKES THIS VALID: the bootstrap must reproduce the estimator it brackets.
# snpR weights each SNP by the number of individuals genotyped there ((maj.count + min.count)/2),
# so the same weights go to the resampler. Resampling unit = the RAD locus (SNPs within one
# ~400 bp locus are in near-complete linkage).

# --- generic block bootstrap (ported from the dahlbomii pipeline) -------------
# One row per SNP; `block_col` is the resampling unit; `weight_col` optional.
# Returns c(mean, lwr, upr); lwr/upr are NA when there are fewer than 2 blocks
# rather than an error, so one thin population cannot abort the whole table.
block_bootstrap_ci <- function(df, value_col, block_col, weight_col = NULL,
                               n_boot = params$n_boots, level = 0.95,
                               seed = params$seed_boot) {
  v <- df[[value_col]]
  w <- if (is.null(weight_col)) rep(1, nrow(df)) else df[[weight_col]]
  b <- df[[block_col]]
  ok <- is.finite(v) & is.finite(w)
  v <- v[ok]; w <- w[ok]; b <- b[ok]
  if (!length(v)) return(c(mean = NA_real_, lwr = NA_real_, upr = NA_real_))

  point <- sum(v * w) / sum(w)
  idx <- split(seq_along(v), b)
  if (length(idx) < 2) return(c(mean = point, lwr = NA_real_, upr = NA_real_))

  set.seed(seed)
  blocks <- names(idx)
  est <- vapply(seq_len(n_boot), function(i) {
    take <- unlist(idx[sample(blocks, length(blocks), replace = TRUE)], use.names = FALSE)
    sum(v[take] * w[take]) / sum(w[take])
  }, numeric(1))

  a <- (1 - level) / 2
  c(mean = point,
    lwr  = unname(stats::quantile(est, a,     na.rm = TRUE)),
    upr  = unname(stats::quantile(est, 1 - a, na.rm = TRUE)))
}

# Fis needs its own estimator. snpR does NOT report a weighted mean of the
# per-SNP fis column; it reports the Weir & Cockerham ratio
#
#   weighted_mean_fis = 1 - weighted.mean(c, w = nk) / weighted.mean(b + c, w = nk)
#
# over the per-SNP variance components (calc_fis source). Bootstrapping the mean
# of the fis column instead brackets a different quantity -- it came out 5-22%
# below snpR's value depending on the population, far outside the interval width.
# So the resampler recomputes the ratio on each replicate.
block_bootstrap_ratio_ci <- function(df, num_col, den_col, weight_col, block_col,
                                     n_boot = params$n_boots, level = 0.95,
                                     seed = params$seed_boot) {
  num <- df[[num_col]]; den <- df[[den_col]]; w <- df[[weight_col]]; b <- df[[block_col]]
  ok <- is.finite(num) & is.finite(den) & is.finite(w)
  num <- num[ok]; den <- den[ok]; w <- w[ok]; b <- b[ok]
  if (!length(num)) return(c(mean = NA_real_, lwr = NA_real_, upr = NA_real_))

  ratio <- function(i) 1 - sum(w[i] * num[i]) / sum(w[i] * den[i])
  point <- ratio(seq_along(num))
  idx <- split(seq_along(num), b)
  if (length(idx) < 2) return(c(mean = point, lwr = NA_real_, upr = NA_real_))

  set.seed(seed)
  blocks <- names(idx)
  est <- vapply(seq_len(n_boot), function(i)
    ratio(unlist(idx[sample(blocks, length(blocks), replace = TRUE)], use.names = FALSE)),
    numeric(1))

  a <- (1 - level) / 2
  c(mean = point,
    lwr  = unname(stats::quantile(est, a,     na.rm = TRUE)),
    upr  = unname(stats::quantile(est, 1 - a, na.rm = TRUE)))
}

# Stacks SNP ids are "<locus>:<col>:<strand>"; the locus is the block.
locus_of <- function(x) sub(":.*$", "", as.character(x))

# --- counts-based estimators (moved from summary_stats_global.R; also used by summary_stats_demes.R) ---
# Input: long data.frame key, pop, a (allele count), n (called copies). Rarefied quantities use, per
# site, g = the smallest n among populations (>= 2), as an ADZE-style rarefaction.
count_stats <- function(d) {
  pops_d <- sort(unique(d$pop))
  # a few SNPs share CHROM+POS (overlapping RAD loci): number the repeats
  d$key <- paste(d$key, ave(seq_along(d$key), d$pop, d$key, FUN = seq_along))
  A <- tidyr::pivot_wider(d[, c("key", "pop", "a")], names_from = pop, values_from = a)
  N <- tidyr::pivot_wider(d[, c("key", "pop", "n")], names_from = pop, values_from = n)
  A <- as.matrix(A[, pops_d]); N <- as.matrix(N[, pops_d])
  A[is.na(A)] <- 0; N[is.na(N)] <- 0
  g <- pmax(apply(N, 1, min), 2)
  ok <- apply(N, 1, min) >= 2
  p_pres <- function(c, n) ifelse(n >= g, 1 - exp(lchoose(n - c, g) - lchoose(n, g)), NA)
  P1 <- P2 <- A
  for (k in seq_along(pops_d)) {
    P1[, k] <- p_pres(A[, k], N[, k]); P2[, k] <- p_pres(N[, k] - A[, k], N[, k])
  }
  P1 <- P1[ok, , drop = FALSE]; P2 <- P2[ok, , drop = FALSE]
  dplyr::bind_rows(lapply(seq_along(pops_d), function(k) {
    a <- A[, k]; n <- N[, k]; s <- n >= 2
    pi_s <- 2 * a[s] * (n[s] - a[s]) / (n[s] * (n[s] - 1))
    he_s <- 2 * (a[s] / n[s]) * (1 - a[s] / n[s])
    w <- n[s] / 2
    S <- sum(a[s] > 0 & a[s] < n[s]); khat <- sum(pi_s)
    nn <- round(mean(n[s])); i <- seq_len(nn - 1)
    a1 <- sum(1 / i); a2 <- sum(1 / i^2)
    b1 <- (nn + 1) / (3 * (nn - 1)); b2 <- 2 * (nn^2 + nn + 3) / (9 * nn * (nn - 1))
    c1 <- b1 - 1 / a1; c2 <- b2 - (nn + 2) / (a1 * nn) + a2 / a1^2
    e1 <- c1 / a1; e2 <- c2 / (a1^2 + a2)
    oth <- setdiff(seq_along(pops_d), k)
    priv <- sum(P1[, k] * apply(1 - P1[, oth, drop = FALSE], 1, prod) +
                P2[, k] * apply(1 - P2[, oth, drop = FALSE], 1, prod), na.rm = TRUE)
    data.frame(Population = pops_d[k], n_snps = sum(s),
               `Seg. Sites` = sum(P1[, k] + P2[, k] - 1, na.rm = TRUE),
               He = weighted.mean(he_s, w), Pi = weighted.mean(pi_s, w),
               Richness = mean(P1[, k] + P2[, k], na.rm = TRUE), Private = priv,
               theta_W = S / a1 / sum(s), `Tajima's D` = (khat - S / a1) / sqrt(e1 * S + e2 * S * (S - 1)),
               mean_copies = mean(n[s]), check.names = FALSE)
  }))
}

