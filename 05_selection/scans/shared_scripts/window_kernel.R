# window_kernel.R  Harmonized window grid + kernels shared by every genomic scan (D8)
# Sourced after project_tools/config.R. One grid per sigma, used by EVERY track
# (Fst, PBS, pi, Tajima's D, CLR, LD), so tracks join by (chr, position) exactly.
#
#   sigma   OT_SIGMA (kb; one of params$scan_sigmas_kb). Default 50.
#   step    sigma * params$scan_step_frac (= sigma/2)
#   centres seq(0, max_pos + step, by = step) per chromosome -- the same centres
#           snpR::calc_smoothed_averages puts (it starts at 0 and runs to the last
#           SNP + step). max_pos = last mac1 site on the chromosome, so every track
#           shares one grid regardless of its own SNP set.
#   Gaussian tracks (Fst, PBS, pi): weight exp(-d^2 / 2 sigma^2), truncated at
#           |d| <= 3 sigma. NOTE: snpR's triple_sigma=TRUE is NOT this kernel -- it
#           multiplies sigma by 3 before the Gaussian (sd = 3 sigma, cut at 1 sd),
#           and its do_bootstraps then uses sd = sigma for the null. That is why
#           the kernel and the bootstrap are implemented here (2026-10-15).
#   Fixed tracks (CLR, LD, Tajima's D): unweighted, centre +/- params$scan_fixed_radius
#           sigmas (2 sigma -> width 4 sigma). CLR is evaluated AT the centre.
#
# Bootstrap null (snpR's scheme, our kernel): a null window keeps the layout of a
# real window (positions -> weights) but its sites' values are drawn at random from
# the same ranking compartment (autosomes / X); p = share of null windows with the
# same number of sites (n-bin) at least as extreme as the observed window.

scan_sigma <- as.numeric(Sys.getenv("OT_SIGMA", "50"))
if (!scan_sigma %in% params$scan_sigmas_kb)
  stop("OT_SIGMA must be one of ", paste(params$scan_sigmas_kb, collapse = ", "), " (got ", scan_sigma, ")")
scan_sig_bp  <- scan_sigma * 1000
scan_step_bp <- scan_sig_bp * params$scan_step_frac
scan_fix_bp  <- scan_sig_bp * params$scan_fixed_radius
sigma_tag    <- paste0("sigma", scan_sigma)

# Chromosomes scanned by every track (SweepFinder2's list minus the low-density ones)
scan_chroms <- setdiff(sf_chroms, pbs_drop_chroms)
dir_grid <- file.path("05_selection/scans/shared_files/grids", sigma_tag)

# Window unit (OT_UNIT): "grid" (default; regular centres every step) or "gene"
# (one window per gene model: the gene body plus a flank, D8-genes). Every window
# has a core [start, end]: on the grid start = end = position; for a gene,
# position = body midpoint and the kernel distance is measured to the body
# (0 inside it). Both units share 05_selection/scans/ (merged 2026-10-16): gene
# outputs sit next to the grid ones, marked by "genes_" in var_tag
# (af_windows_genes_sigma100.rds vs af_windows_sigma100.rds).
scan_unit <- Sys.getenv("OT_UNIT", "grid")
if (!scan_unit %in% c("grid", "gene")) stop("OT_UNIT must be grid or gene (got ", scan_unit, ")")
gs_root <- gs_grid_root <- "05_selection/scans"
f_genes <- "05_selection/scans/shared_files/genes/genes.tsv"

# Flat output layout (2026-10-15): <analysis>/files/<name>_<var_tag>.<ext> for data,
# <analysis>/<name>_<var_tag>.png for figures. var_tag = sigma, plus the repeat mask
# only when it is not the canonical low_complexity (e.g. sigma50, sigma50_maskNone).
mask_sfx <- if (identical(repeat_mask, "low_complexity")) "" else paste0("_", mask_var)
grid_var_tag <- paste0(sigma_tag, mask_sfx)                      # the grid run of this sigma
var_tag  <- paste0(if (scan_unit == "gene") "genes_", grid_var_tag)
scan_dir <- function(...) { d <- file.path(gs_root, ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

# Gene windows: data.frame(chr, position, start, end, id), one row per gene model on
# the scanned chromosomes, sorted by chromosome and midpoint. Written once by
# scans/shared_scripts/gene_windows.R (from gene_models/go.rds), so CCAD needs
# only the .tsv.
gene_windows <- function() {
  if (!file.exists(f_genes)) stop("Missing ", f_genes, " -- run scans/shared_scripts/gene_windows.R")
  read.delim(f_genes, colClasses = c(chr = "character", id = "character"))
}

# Common grid: data.frame(chr, position[, start, end, id]). Built once per sigma from
# the mac1 sites (OT_UNIT=grid), or the gene table (OT_UNIT=gene).
scan_grid <- function() {
  if (scan_unit == "gene") return(gene_windows())
  f <- file.path(dir_grid, "grid.tsv")
  if (file.exists(f)) return(read.delim(f, colClasses = c(chr = "character")))
  ac <- read_ac("Italy")
  g <- do.call(rbind, lapply(scan_chroms, function(ch) {
    mx <- max(ac$POS[ac$CHROM == ch])
    data.frame(chr = ch, position = seq(0, mx + scan_step_bp, by = scan_step_bp))
  }))
  dir.create(dir_grid, recursive = TRUE, showWarnings = FALSE)
  write.table(g, f, sep = "\t", row.names = FALSE, quote = FALSE)
  g
}

# Per-population allele counts (mac1 R95 sites). Autosomes from all_sites_ac.tsv,
# the X from x_hap_ac.tsv (haploid males, D6) -- the diploid chr8 rows are dropped.
read_ac <- function(pop) {
  d <- file.path(dir_allele_counts, pop)
  a <- read.delim(file.path(d, "all_sites_ac.tsv"), header = FALSE,
                  col.names = c("CHROM", "POS", "AC", "AN"), colClasses = c("character", rep("integer", 3)))
  x <- read.delim(file.path(d, "x_hap_ac.tsv"), header = FALSE,
                  col.names = c("CHROM", "POS", "AC", "AN"), colClasses = c("character", rep("integer", 3)))
  a <- rbind(a[a$CHROM != x_chrom, ], x)
  a[a$CHROM %in% scan_chroms, ]
}

# Site filter (D8): global minor-allele count >= params$scan_mac over the five
# countries (drops singletons, keeps the rare tail -- no maf filter).
# A, N: sites x populations count matrices.
mac_keep <- function(A, N) {
  a <- rowSums(A, na.rm = TRUE); n <- rowSums(N, na.rm = TRUE)
  pmin(a, n - a) >= params$scan_mac
}

# Sparse window x site weight matrix for one chromosome.
# pos: sorted site positions; window cores [start, end] (start = end = the centre on
# the grid; the gene body for genes); radius in bp beyond the core; gaussian ->
# weight exp(-d^2 / 2 sd^2), d = distance to the core (0 inside it).
window_matrix <- function(pos, start, radius, gaussian = TRUE, sd = scan_sig_bp, end = start) {
  lo <- findInterval(start - radius - 0.5, pos) + 1L         # first site >= start - r
  hi <- findInterval(end + radius, pos)                       # last site  <= end + r
  n  <- pmax(hi - lo + 1L, 0L)
  i  <- rep(seq_along(start), n)
  j  <- unlist(Map(function(a, b) if (b >= a) a:b else integer(0), lo, hi), use.names = FALSE)
  d  <- pmax(0, start[i] - pos[j], pos[j] - end[i])
  x  <- if (gaussian) exp(-d^2 / (2 * sd^2)) else rep(1, length(j))
  Matrix::sparseMatrix(i = i, j = j, x = x, dims = c(length(start), length(pos)))
}

# Window cores: the centre on the grid, the body for genes.
win_start <- function(grid) if (is.null(grid$start)) grid$position else grid$start
win_end   <- function(grid) if (is.null(grid$end))   grid$position else grid$end

# Genome-wide weight matrix over the grid (block-diagonal by chromosome).
# sites: data.frame(CHROM, POS) in grid chromosome order, sorted within chromosome.
grid_matrix <- function(grid, sites, radius, gaussian = TRUE) {
  st <- win_start(grid); en <- win_end(grid)
  blocks <- lapply(scan_chroms, function(ch) { g <- grid$chr == ch
    window_matrix(sites$POS[sites$CHROM == ch], st[g], radius, gaussian, end = en[g]) })
  Matrix::bdiag(blocks)
}

# Null window layouts: n_null windows drawn from the real windows of each
# compartment; each keeps its weight vector but its sites become random sites of
# that compartment. Returns list(W = sparse null weight matrix (n_null x n_sites),
# n = sites per null window, cmp = compartment). Shared across statistics, so a
# multi-statistic quantity (PBS) is computed on the same random sites.
null_layouts <- function(W, site_cmp, win_cmp, n_null, seed = 1) {
  set.seed(seed)
  Wr <- methods::as(W, "RsparseMatrix")                       # row-compressed: row r = x[(p[r]+1):p[r+1]]
  out <- lapply(unique(win_cmp), function(cc) {
    wins <- which(win_cmp == cc & diff(Wr@p) > 0)
    pool <- which(site_cmp == cc)
    pick <- wins[sample.int(length(wins), n_null, replace = TRUE)]
    k <- lapply(pick, function(r) Wr@x[seq.int(Wr@p[r] + 1L, length.out = Wr@p[r + 1L] - Wr@p[r])])
    nn <- lengths(k)
    list(i = rep(seq_along(pick), nn), j = pool[sample.int(length(pool), sum(nn), replace = TRUE)],
         x = unlist(k), n = nn, cmp = rep(cc, length(pick)))
  })
  off <- cumsum(c(0, vapply(out, function(o) length(o$n), 0)))[seq_along(out)]
  W0 <- Matrix::sparseMatrix(i = unlist(Map(function(o, s) o$i + s, out, off)),
                             j = unlist(lapply(out, `[[`, "j")), x = unlist(lapply(out, `[[`, "x")),
                             dims = c(sum(vapply(out, function(o) length(o$n), 0)), length(site_cmp)))
  list(W = W0, n = unlist(lapply(out, `[[`, "n")), cmp = unlist(lapply(out, `[[`, "cmp")))
}

# One-sided bootstrap p: obs vs null of the same compartment and n-bin.
# dirn "high" (Fst, PBS) or "low" (pi, D). n bins = deciles of the null n.
# type "z" (default): normal tail from the bin's null mean/sd -- an empirical p is
# floored at 1/(1 + bin size) ~ 5e-4, far above what BY over ~10^4 windows needs,
# so nothing could ever pass FDR. type "emp": the empirical p (kept as diagnostic).
boot_p <- function(obs, n_obs, cmp_obs, null, n_null, cmp_null, dirn, type = c("z", "emp")) {
  type <- match.arg(type)
  p <- rep(NA_real_, length(obs))
  for (cc in unique(cmp_obs)) {
    nv <- null[cmp_null == cc]; nn <- n_null[cmp_null == cc]
    ok <- !is.na(nv); nv <- nv[ok]; nn <- nn[ok]
    br <- unique(quantile(nn, seq(0, 1, 0.1)))
    bn <- if (length(br) > 1) findInterval(nn, br, rightmost.closed = TRUE) else rep(1L, length(nn))
    i <- which(cmp_obs == cc & !is.na(obs))
    bo <- if (length(br) > 1) pmin(pmax(findInterval(n_obs[i], br, rightmost.closed = TRUE), 1L), max(bn)) else rep(1L, length(i))
    for (b in unique(bo)) {
      s <- sort(nv[bn == b]); ii <- i[bo == b]
      if (type == "z") {
        zz <- (obs[ii] - mean(s)) / sd(s)
        p[ii] <- if (dirn == "high") pnorm(zz, lower.tail = FALSE) else pnorm(zz)
        next
      }
      ext <- if (dirn == "high") length(s) - findInterval(obs[ii] - 1e-12, s) else findInterval(obs[ii] + 1e-12, s)
      p[ii] <- (1 + ext) / (1 + length(s))
    }
  }
  p
}

# Empirical one-sided p within compartment (tracks without a bootstrap: CLR, LD).
emp_p <- function(v, cmp, dirn) {
  p <- rep(NA_real_, length(v))
  for (cc in unique(cmp)) { i <- which(cmp == cc & !is.na(v)); if (!length(i)) next
    r <- rank(if (dirn == "high") -v[i] else v[i], ties.method = "max")
    p[i] <- r / length(i) }
  p
}

padj_by <- function(p) { o <- rep(NA_real_, length(p)); ok <- !is.na(p)
  o[ok] <- p.adjust(p[ok], "BY"); o }

# Ranking compartment of a chromosome: the X apart (D6); chr5 apart with OT_CHR5_SEP=1.
chr5_sep <- Sys.getenv("OT_CHR5_SEP", "0") == "1"
compartment <- function(chr) ifelse(chr %in% x_chrom, "X", if (chr5_sep) ifelse(chr == "chr5", "chr5", "A") else "A")
