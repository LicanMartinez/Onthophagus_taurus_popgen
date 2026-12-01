# baypass_input.R  BayPass allele-count input for the drift-aware calibration of the
# differentiation scans (D10, admin_docs/PLAN.md; Gautier 2015, Olazcuaga et al. 2020).
#
# Sites: exactly the scan sites of shared_scripts/af_scan.R -- mac1 R95, sites
# common to every group, low-complexity mask, global mac >= params$scan_mac, scanned
# chromosomes only; the X (chr8) with haploid males (x_hap_ac.tsv, D6).
# Groups: OT_BP_SET = demes9 (default, the main analysis: 3 natives + 3 Australian +
# 3 North American demes) or countries5 (check, the five PBS populations).
# Compartments, each with its own files (one Omega per compartment):
#   auto  chr1-3, Schr6, chr7, chr10, chr11   (Omega estimated here)
#   chr5  the inversion chromosome (run with the auto Omega and with its own)
#   X     chr8, hemizygous males (Ne ~ 3/4: its own Omega)
# Omega subset: one random SNP per RAD tag (SNPs < 1 kb apart = one tag); tags sit
# ~250 kb apart, so the subset is close to unlinked.
# Full runs: the compartment's SNPs dealt round-robin into chunks (Omega fixed), the
# BayPass manual's recipe for large data sets.
#
# Outputs: 05_selection/scans/baypass/<set>/files/
#   geno_<comp>_omega.txt, geno_<comp>_c<k>.txt   counts, 2 x npop columns (ref alt)
#   snps_<comp>.tsv   CHROM POS comp chunk idx (row in its chunk) omega (in the subset)
#   pops.txt, contrasts.txt, contrasts_names.txt, sample_sizes_<comp>.txt
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/baypass_input.R

source("05_selection/scans/shared_scripts/scan_config.R")
source("05_selection/scans/shared_scripts/window_kernel.R")
set.seed(20261019)

bp_set <- Sys.getenv("OT_BP_SET", "demes9")
if (bp_set == "demes9") {
  pops <- c("Spain", "France", "Italy", "Australia_West", "Australia_East", "Australia_Canberra",
            "USA_Florida", "USA_east", "USA_midWest")
  dir_allele_counts <- paste0(dir_allele_counts, "_demes9")
} else if (bp_set == "demes9_r80mac3") {
  # SNP-filter sensitivity: demes9 groups on a relaxed Stacks set (>= 80 % per deme, mac >= 3)
  pops <- c("Spain", "France", "Italy", "Australia_West", "Australia_East", "Australia_Canberra",
            "USA_Florida", "USA_east", "USA_midWest")
  dir_allele_counts <- paste0(dir_allele_counts, "_demes9_r80mac3")
  params$scan_mac <- 3
} else if (bp_set %in% c("demes9b", "demes7b", "demes7u")) {
  # D14 deme-set check: Italy split in its two RADpainter coancestry clusters, Australia as East vs
  # West+Canberra (RADpainter); demes7b also drops Spain and France (not sources per ABC)
  pops <- c("Spain", "France", "Italy_A", "Italy_B", "Australia_East", "Australia_WestCanberra",
            "USA_Florida", "USA_east", "USA_midWest")
  if (bp_set == "demes7b") pops <- pops[-(1:2)]
  if (bp_set == "demes7u") pops <- c(pops[1:6], "USA")   # USA pooled (RADpainter shows little structure there)
  dir_allele_counts <- paste0(dir_allele_counts, "_demes9b")
} else if (bp_set == "demes10") {
  # demes9 with Italy split in its two RADpainter clusters: isolates the Italy split from the Australia regrouping
  pops <- c("Spain", "France", "Italy_A", "Italy_B", "Australia_West", "Australia_East", "Australia_Canberra",
            "USA_Florida", "USA_east", "USA_midWest")
  dir_allele_counts <- paste0(dir_allele_counts, "_demes9b")
} else if (bp_set == "countries5") {
  pops <- c("Spain", "France", "Italy", "Australia", "USA")
} else stop("OT_BP_SET must be demes9, demes9_r80mac3, demes9b, demes7b, demes7u, demes10 or countries5 (got ", bp_set, ")")
is_italy <- startsWith(pops, "Italy")
range_of <- ifelse(pops %in% c("Spain", "France") | is_italy, "native",
                   ifelse(startsWith(pops, "Australia"), "Australia", "USA"))
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
D <- bp_dir(bp_set, "files"); dir.create(D, recursive = TRUE, showWarnings = FALSE)
chunk_n <- 20000L   # SNPs per full-run chunk

# --- sites x groups (as af_scan.R) --------------------------------------------------
ac <- lapply(setNames(pops, pops), read_ac)
key <- function(d) paste(d$CHROM, d$POS)
common <- Reduce(intersect, lapply(ac, key))
sites <- ac[[1]][match(common, key(ac[[1]])), c("CHROM", "POS")]
sites <- sites[order(match(sites$CHROM, scan_chroms), sites$POS), ]
mask_set <- if (bp_set == "demes9_r80mac3") "r80mac3" else "mac1"   # flags from repeat_mask.R / repeat_flags_r80mac3.R
sites <- sites[repeat_keep(data.frame(CHROM = sites$CHROM, position = sites$POS), mask_set), ]
k <- key(sites)
A <- sapply(ac, function(d) d$AC[match(k, key(d))]); N <- sapply(ac, function(d) d$AN[match(k, key(d))])
keep <- mac_keep(A, N)
sites <- sites[keep, ]; A <- A[keep, , drop = FALSE]; N <- N[keep, , drop = FALSE]
message(sprintf("[%s] %d sites x %d groups", bp_set, nrow(sites), length(pops)))

sites$comp <- ifelse(sites$CHROM == x_chrom, "X", ifelse(sites$CHROM == "chr5", "chr5", "auto"))
# RAD tag = run of SNPs with gaps < 1 kb on a chromosome
gap <- c(Inf, diff(sites$POS)); gap[c(TRUE, sites$CHROM[-1] != sites$CHROM[-nrow(sites)])] <- Inf
sites$tag <- cumsum(gap >= 1000)
pick <- tapply(seq_len(nrow(sites)), sites$tag, function(i) if (length(i) == 1) i else sample(i, 1))
sites$omega <- seq_len(nrow(sites)) %in% unlist(pick)

write_geno <- function(i, f) {
  m <- matrix(0L, length(i), 2 * length(pops))
  m[, c(TRUE, FALSE)] <- N[i, ] - A[i, ]   # ref
  m[, c(FALSE, TRUE)] <- A[i, ]            # alt
  write.table(m, file.path(D, f), sep = " ", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

snp_tab <- list()
for (cp in c("auto", "chr5", "X")) {
  i <- which(sites$comp == cp)
  io <- i[sites$omega[i]]
  write_geno(io, sprintf("geno_%s_omega.txt", cp))
  nch <- ceiling(length(i) / chunk_n)
  ch <- rep_len(seq_len(nch), length(i))           # round-robin: every chunk spans the genome
  idx <- ave(seq_along(i), ch, FUN = seq_along)
  for (c in seq_len(nch)) write_geno(i[ch == c], sprintf("geno_%s_c%d.txt", cp, c))
  snp_tab[[cp]] <- data.frame(sites[i, c("CHROM", "POS", "comp")], chunk = ch, idx = idx,
                              omega = sites$omega[i])
  # haploid sample size per group (max copies), for simulate.baypass() PODs
  writeLines(paste(apply(N[i, , drop = FALSE], 2, max), collapse = " "),
             file.path(D, sprintf("sample_sizes_%s.txt", cp)))
  message(sprintf("  %-4s %6d SNPs, %5d in the Omega subset, %d chunks", cp, length(i), length(io), nch))
}
write.table(do.call(rbind, snp_tab), file.path(D, "snps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- contrasts (C2): +1 focal group, -1 reference group, 0 left out ------------------
ctr <- list(
  aus_vs_native = ifelse(range_of == "Australia", 1, ifelse(range_of == "native", -1, 0)),
  aus_vs_italy  = ifelse(range_of == "Australia", 1, ifelse(is_italy, -1, 0)),
  usa_vs_native = ifelse(range_of == "USA", 1, ifelse(range_of == "native", -1, 0)),
  usa_vs_aus    = ifelse(range_of == "USA", 1, ifelse(range_of == "Australia", -1, 0)),
  inv_vs_native = ifelse(range_of == "native", -1, 1),
  italy_vs_spfr = ifelse(is_italy, 1, ifelse(range_of == "native", -1, 0)),  # control
  # one vs all (per population; with demes9 a range's demes go together). Naive w.r.t. the
  # ABC topology: a change shared through the bridgehead (Australia -> USA) sits on both
  # sides and is attenuated; France (Italy x Spain admixture) is low by construction.
  spain_vs_all  = ifelse(pops == "Spain", 1, -1),
  france_vs_all = ifelse(pops == "France", 1, -1),
  italy_vs_all  = ifelse(is_italy, 1, -1),
  aus_vs_all    = ifelse(range_of == "Australia", 1, -1),
  usa_vs_all    = ifelse(range_of == "USA", 1, -1)
)
ctr <- ctr[sapply(ctr, function(v) any(v == 1) && any(v == -1))]   # demes7b: no Spain / France contrasts
write.table(do.call(rbind, ctr), file.path(D, "contrasts.txt"), sep = " ", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
writeLines(names(ctr), file.path(D, "contrasts_names.txt"))
writeLines(pops, file.path(D, "pops.txt"))
message("baypass_input.R completed successfully")
