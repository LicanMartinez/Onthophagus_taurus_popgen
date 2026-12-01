# usa_source_deme.R  R5a, descriptive step (D7, 2026-10-14): which Australian deme
# (West / East / Canberra) is closest to North America?
#
# ABC R3 places the North American founding in Australia, but not in which deme. Before
# spending an ABC round (R5a) we ask whether any deme stands out descriptively:
#   - Hudson Fst (ratio of averages) and Nei's D between USA and each deme
#   - f3(USA; deme, Italy): more negative/smaller = USA shares more drift with that deme
#   - "Australian-derived" alleles: absent from all native samples (Spain/France/Italy),
#     present in USA, and how many of them each deme carries (n-corrected by rarefaction to
#     the smallest deme, 2N = 20)
# Autosomes only (chr8 = X, D6). Uncertainty by block bootstrap over 1 Mb blocks.
#
# Inputs:  <OT_DATA_ROOT>/00_shared_.../02_populations/populations_maf1_R95_all192/populations.snps.vcf
#          00_shared_.../01_data/popmaps/demes/samples_<DEME>.txt
# Outputs: 02_structure/usa_source_deme/files/usa_source_deme.csv
#
#   OT_DATA_ROOT=<main checkout> Rscript 02_structure/usa_source_deme/scripts/usa_source_deme.R

data_root <- Sys.getenv("OT_DATA_ROOT", ".")
vcf <- file.path(data_root, "00_shared_preProcessingAndAnalysis/02_populations",
                 "populations_maf1_R95_all192/populations.snps.vcf")
dem_dir <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/demes"
out_dir <- "02_structure/usa_source_deme/files"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

ln  <- readLines(vcf)
hdr <- strsplit(ln[grep("^#CHROM", ln)], "\t")[[1]]
dat <- ln[!startsWith(ln, "#")]
f   <- do.call(rbind, strsplit(dat, "\t", fixed = TRUE))
chrom <- f[, 1]; pos <- as.numeric(f[, 2])
gt  <- substr(f[, 10:ncol(f)], 1, 3)
dos <- matrix(NA_real_, nrow(gt), ncol(gt), dimnames = list(NULL, hdr[10:length(hdr)]))
dos[gt == "0/0"] <- 0; dos[gt == "0/1" | gt == "1/0"] <- 1; dos[gt == "1/1"] <- 2
auto <- chrom != "chr8"
dos <- dos[auto, ]; chrom <- chrom[auto]; pos <- pos[auto]
block <- paste(chrom, floor(pos / 1e6))

samp <- function(d) readLines(file.path(dem_dir, paste0("samples_", d, ".txt")))
demes <- c(West = "Australia_West", East = "Australia_East", Canberra = "Australia_Canberra")
grp <- c(lapply(demes, samp), list(USA = samp("USA"), Italy = samp("Italy"),
                                   Native = c(samp("Italy"), samp("Spain"), samp("France"))))
grp <- lapply(grp, intersect, colnames(dos))
print(sapply(grp, length))

ac <- function(s) rowSums(dos[, s, drop = FALSE], na.rm = TRUE)
an <- function(s) 2 * rowSums(!is.na(dos[, s, drop = FALSE]))
A <- lapply(grp, ac); N <- lapply(grp, an); P <- Map(`/`, A, N)

hud <- function(a, b, idx) {      # Hudson Fst, ratio of averages (Bhatia et al. 2013)
  p1 <- P[[a]][idx]; p2 <- P[[b]][idx]; n1 <- N[[a]][idx]; n2 <- N[[b]][idx]
  num <- (p1 - p2)^2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
  den <- p1 * (1 - p2) + p2 * (1 - p1)
  sum(num, na.rm = TRUE) / sum(den, na.rm = TRUE)
}
nei <- function(a, b, idx) {
  p1 <- P[[a]][idx]; p2 <- P[[b]][idx]
  jx <- sum(p1^2 + (1 - p1)^2, na.rm = TRUE); jy <- sum(p2^2 + (1 - p2)^2, na.rm = TRUE)
  jxy <- sum(p1 * p2 + (1 - p1) * (1 - p2), na.rm = TRUE)
  -log(jxy / sqrt(jx * jy))
}
f3 <- function(c, a, b, idx) {    # Patterson f3(C; A, B), unbiased, normalised by 2 h_C
  pc <- P[[c]][idx]; nc <- N[[c]][idx]
  hc <- pc * (1 - pc) * nc / (nc - 1)
  t3 <- (pc - P[[a]][idx]) * (pc - P[[b]][idx]) - hc / nc
  sum(t3, na.rm = TRUE) / sum(2 * hc, na.rm = TRUE)
}
# Australian-derived alleles: alt or ref allele absent in all natives, present in USA.
der_alt <- A$Native == 0 & A$USA > 0
der_ref <- A$Native == N$Native & A$USA < N$USA
rare_carry <- function(d, idx, n = 20) {  # P(allele seen in n draws of deme d), summed
  k <- ifelse(der_alt[idx], A[[d]][idx], N[[d]][idx] - A[[d]][idx]); m <- N[[d]][idx]
  ok <- (der_alt | der_ref)[idx] & m >= n
  sum(1 - exp(lchoose(m[ok] - k[ok], n) - lchoose(m[ok], n)))
}

stat_all <- function(idx) unlist(lapply(names(demes), function(d) c(
  setNames(hud("USA", d, idx), paste0("fst_", d)),
  setNames(nei("USA", d, idx), paste0("nei_", d)),
  setNames(f3("USA", d, "Italy", idx), paste0("f3_", d)),
  setNames(rare_carry(d, idx), paste0("derived_", d)))))

all_idx <- seq_along(block)
obs <- stat_all(all_idx)
blocks <- split(all_idx, block)
boot <- replicate(200, stat_all(unlist(blocks[sample(length(blocks), replace = TRUE)])))
res <- data.frame(stat = names(obs), value = obs,
                  lo = apply(boot, 1, quantile, 0.025), hi = apply(boot, 1, quantile, 0.975))
# Pairwise rank stability: fraction of replicates in which each deme is the closest
for (s in c("fst", "nei", "f3")) {
  m <- boot[paste0(s, "_", names(demes)), ]
  print(table(names(demes)[apply(m, 2, which.min)]) / ncol(m))
}
m <- boot[paste0("derived_", names(demes)), ]
print(table(names(demes)[apply(m, 2, which.max)]) / ncol(m))
cat("derived alleles in USA:", sum(der_alt | der_ref), "\n")
print(res, digits = 4)
write.csv(res, file.path(out_dir, "usa_source_deme.csv"), row.names = FALSE)
