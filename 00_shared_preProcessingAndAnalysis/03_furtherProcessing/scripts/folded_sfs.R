# folded_sfs.R  Projected folded SFS per population + Stairway Plot 2 blueprints
# Revision item G2.1b (Molecular Ecology): the SFS input for the demographic
# trajectory. Built on the coding-excluded site list from module 17.
#
# Two things here are not just "count the minor alleles":
#
# 1. HYPERGEOMETRIC PROJECTION. Even at R>=95% the number of called chromosomes
#    (AN) varies from site to site, and a site with fewer called chromosomes
#    cannot contribute to the high-frequency bins. Binning raw minor-allele
#    counts across sites with different AN therefore inflates the low-frequency
#    tail -- which is exactly the part of the SFS a bottleneck is read from, so
#    the artefact mimics the signal. Every site is instead projected down to a
#    common m chromosomes: a site with (ac, an) contributes dhyper(j, ac, an-ac, m)
#    to bin j. Sites with an < m cannot be projected and are dropped.
# 2. L IS TRACKED THROUGH EVERY FILTER. theta = 4*Ne*mu*L, so L must count the
#    callable sites the SFS was actually drawn from -- here the exact Stacks
#    figure, scaled by the non-coding fraction (module 17) and then by the
#    fraction of sites that survived projection.
#
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/{noncoding_sites.tsv,neutral_summary.rds}
#          05_selection/out/sweepfinder/<pop>/all_sites_ac.tsv
#          config: params$sfs_project_frac / sp2_* , wsl_* paths
# Outputs: 00_shared_preProcessingAndAnalysis/03_furtherProcessing/sfs/sfs_<pop>.txt        (bins, human-readable)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/sfs/<pop>.blueprint      (LF-only, for SP2)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/sfs/sfs_summary.rds|csv

source("project_tools/config.R")

sites_in <- file.path(dir_neutral_noncoding, "noncoding_sites.tsv")
summ_in  <- file.path(dir_neutral_noncoding, "neutral_summary.rds")
for (f in c(sites_in, summ_in)) {
  if (!file.exists(f)) stop("Missing input: ", f,
    "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/neutral_noncoding.R")
}

neutral <- readRDS(summ_in)
pops    <- params$gone_pops          # Italy, Australia, USA -- the PBS trio

# LF-only writer. R on Windows emits CRLF, and the Java blueprint parser reads
# the trailing \r as part of the last field ("true\r" != "true"), which fails in
# a way that only shows up ~1200 java invocations later.
write_lf <- function(lines, path) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), con)
}

noncoding <- read.table(sites_in, sep = "\t", header = FALSE,
                        col.names = c("CHROM", "POS"),
                        colClasses = c("character", "integer"))
noncoding_key <- paste0(noncoding$CHROM, ":", noncoding$POS)
message("Non-coding sites available: ", length(noncoding_key))

summary_rows <- list()

for (pop in pops) {
  ac_in <- file.path(dir_allele_counts, pop, "all_sites_ac.tsv")
  if (!file.exists(ac_in)) {
    warning("Missing ", ac_in, " -- skipping ", pop); next
  }

  ac <- read.table(ac_in, sep = "\t", header = FALSE,
                   col.names = c("CHROM", "POS", "AC", "AN"),
                   colClasses = c("character", "integer", "integer", "integer"))
  ac <- ac[paste0(ac$CHROM, ":", ac$POS) %in% noncoding_key, ]
  ac <- ac[ac$AN > 0, ]
  # D6 (2026-10-13): the X (chr8) is hemizygous in males, but all_sites_ac.tsv
  # (allele_counts.sh, bcftools INFO/AC/AN) counts every sample as diploid, and
  # the X has its own Ne (~3/4 Ne_A), so it cannot share a one-Ne SFS with the
  # autosomes. The SFS is AUTOSOMAL; L shrinks with it through proj_frac below.
  ac <- ac[ac$CHROM != x_chrom, ]

  max_an <- max(ac$AN)
  m <- as.integer(floor(params$sfs_project_frac * max_an))
  if (m %% 2L == 1L) m <- m - 1L          # keep an even number of chromosomes
  keep <- ac$AN >= m
  n_drop <- sum(!keep)
  ac <- ac[keep, ]

  message(sprintf("[%s] max AN = %d -> projecting to m = %d chromosomes (%d/%d sites dropped, %.1f%%)",
                  pop, max_an, m, n_drop, n_drop + nrow(ac),
                  100 * n_drop / (n_drop + nrow(ac))))

  # Expected unfolded SFS after projection: sum over sites of dhyper(j; ac, an-ac, m).
  # Grouping by the distinct (ac, an) pairs turns ~50k dhyper calls into ~a few
  # hundred without changing the result.
  tab <- as.data.frame(table(ac = ac$AC, an = ac$AN), stringsAsFactors = FALSE)
  tab <- tab[tab$Freq > 0, ]
  tab$ac <- as.integer(tab$ac); tab$an <- as.integer(tab$an)

  proj <- numeric(m + 1L)                 # bins 0..m
  for (i in seq_len(nrow(tab))) {
    proj <- proj + tab$Freq[i] * dhyper(0:m, tab$ac[i], tab$an[i] - tab$ac[i], m)
  }

  # Fold: bin k and bin m-k are indistinguishable without an outgroup.
  half <- m %/% 2L
  folded <- numeric(half)
  for (k in seq_len(half)) {
    folded[k] <- if (k == m - k) proj[k + 1L] else proj[k + 1L] + proj[m - k + 1L]
  }
  folded <- round(folded, 4)

  seg_sites <- sum(folded)

  # L: exact Stacks callable-site count, scaled by the non-coding fraction
  # (module 17) and then by the share of non-coding sites that survived
  # projection -- so the denominator matches the numerator at every step.
  proj_frac <- nrow(ac) / length(noncoding_key)   # denominator still includes the X: L_noncoding does
  L_pop <- neutral$L_noncoding * proj_frac

  message(sprintf("[%s] segregating sites (projected) = %.1f | L = %s",
                  pop, seg_sites, format(round(L_pop), big.mark = ",")))

  # sanity: a folded SFS from a real population is decreasing overall. A rising
  # tail almost always means a projection or folding bug, not biology.
  if (folded[1] < folded[half]) {
    warning("[", pop, "] folded SFS is not front-loaded (bin1=", round(folded[1]),
            " < bin", half, "=", round(folded[half]), ") -- inspect before trusting SP2.")
  }

  out_sfs <- file.path(dir_sfs, paste0("sfs_", pop, ".txt"))
  write_lf(c(paste0("# ", pop, " folded SFS, projected to ", m, " chromosomes"),
             paste0("# L = ", round(L_pop), " ; segregating = ", round(seg_sites, 1)),
             paste(folded, collapse = "\t")), out_sfs)
  message("Saved: ", out_sfs)

  # --- SP2 blueprint (WSL-side paths; project_dir on the native fs) -----------
  proj_dir <- paste0(wsl_scratch, "/sp2/", pop, "_sp2_output")
  blueprint <- c(
    paste0("#O. taurus ", pop, " Stairway Plot 2 blueprint (folded, coding-excluded)"),
    paste0("popid: ", pop),
    paste0("nseq: ", m),
    paste0("L: ", round(L_pop)),
    "whether_folded: true",
    paste0("SFS: ", paste(folded, collapse = "\t")),
    paste0("pct_training: ", params$sp2_pct_train),
    # %/% binds tighter than * in R, so the middle term must be parenthesised or
    # `half * 2 %/% 3` silently evaluates to half * 0.
    paste0("nrand: ", paste(c(half - 1L, (half * 2L) %/% 3L, half %/% 3L), collapse = "\t")),
    paste0("project_dir: ", proj_dir),
    paste0("stairway_plot_dir: ", wsl_sp2_dir),
    paste0("ninput: ", params$sp2_ninput),
    paste0("mu: ", format(params$sp2_mu, scientific = TRUE)),
    paste0("year_per_generation: ", params$sp2_gen),
    paste0("plot_title: ", pop),
    "xrange: 0.1,10000", "yrange: 0,0", "xspacing: 2", "yspacing: 2", "fontsize: 12")
  out_bp <- file.path(dir_sfs, paste0(pop, ".blueprint"))
  write_lf(blueprint, out_bp)
  message("Saved: ", out_bp)

  summary_rows[[pop]] <- data.frame(
    pop = pop, max_an = max_an, nseq = m, n_sites = nrow(ac),
    sites_dropped_projection = n_drop, seg_sites = seg_sites,
    L = L_pop, mu = params$sp2_mu, gen = params$sp2_gen
  )
}

if (!length(summary_rows)) stop("No population produced an SFS.")

sfs_summary <- dplyr::bind_rows(summary_rows)
saveRDS(sfs_summary, file.path(dir_sfs, "sfs_summary.rds"))
write.csv(sfs_summary, file.path(dir_sfs, "sfs_summary.csv"), row.names = FALSE)
message("Saved: ", file.path(dir_sfs, "sfs_summary.csv"))
print(sfs_summary)

message("folded_sfs.R completed successfully")
