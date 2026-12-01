# baypass_pods.R  Omega seed check + pseudo-observed data (PODs) for D10
# After baypass_run.sh STEP=omega. For each set (demes9, countries5) and compartment:
#   1. FMD distance (Forstner & Moonen 2003) between the Omega of the 3 seeds -- the
#      chain-convergence check of the BayPass manual (should be ~0 relative to the
#      distance between compartments).
#   2. PODs: simulate.baypass() (BayPass utils) under the seed-1 Omega and Pi-Beta
#      parameters, with the real per-SNP sample sizes (rows of the real N matrix drawn
#      at random -- keeps the haploid-male X and missingness) and the scan's site
#      filter (global mac >= params$scan_mac) applied after simulation. nsnp kept =
#      the compartment's real SNP count, within [30 000, 100 000].
# The POD Omega and the POD XtX / C2 give the neutral null (manual 5.3).
#
# Inputs:  baypass/<set>/files/{geno_<comp>_c*.txt, out/omega_<comp>_s<seed>_*}
#          project_tools/software/baypass_utils.R  (BayPass 3.1 utils, verbatim copy)
# Outputs: baypass/<set>/files/pods/G.pod_<comp> ; baypass/zz_exploratory/deme_sets/comparisons/files/omega_fmd_<sets>.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/baypass_pods.R

source("05_selection/scans/shared_scripts/scan_config.R")
source("project_tools/software/baypass_utils.R")
set.seed(20261019)
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
R <- function(set) bp_dir(set, "files")
comps <- c("auto", "chr5", "X")

# FMD without the geigen dependency: generalized eigenvalues of (m1, m2)
fmd <- function(m1, m2) sqrt(sum(log(Re(eigen(solve(m2, m1), only.values = TRUE)$values))^2))
read_om <- function(set, cp, s) as.matrix(read.table(file.path(R(set), "out", sprintf("omega_%s_s%d_mat_omega.out", cp, s))))
read_counts <- function(f) {
  g <- as.matrix(read.table(f)); j <- seq(1, ncol(g), 2)
  list(Y = g[, j], N = g[, j] + g[, j + 1])
}

fmd_tab <- list()
for (set in strsplit(Sys.getenv("OT_BP_SETS", "demes9 countries5"), " ")[[1]]) {
  dir.create(file.path(R(set), "pods"), showWarnings = FALSE)
  for (cp in comps) {
    om <- lapply(1:3, function(s) read_om(set, cp, s))
    fmd_tab[[length(fmd_tab) + 1]] <- data.frame(set = set, comp = cp,
      s1_s2 = fmd(om[[1]], om[[2]]), s1_s3 = fmd(om[[1]], om[[3]]), s2_s3 = fmd(om[[2]], om[[3]]),
      vs_auto = if (cp == "auto") NA else fmd(om[[1]], read_om(set, "auto", 1)))
    bp <- read.table(file.path(R(set), "out", sprintf("omega_%s_s1_summary_beta_params.out", cp)), header = TRUE)$Mean
    real <- lapply(Sys.glob(file.path(R(set), sprintf("geno_%s_c*.txt", cp))), read_counts)
    N <- do.call(rbind, lapply(real, `[[`, "N"))
    n_keep <- max(min(nrow(N), 100000L), 30000L)   # >= 30 SNPs above the 99.9 % quantile
    sim <- simulate.baypass(omega.mat = om[[1]], nsnp = round(1.3 * n_keep), sample.size = N,
                            beta.pi = bp, pi.maf = 0, suffix = "tmp_unused")
    file.remove("G.tmp_unused")                      # simulate.baypass writes to cwd; we rewrite below
    Y <- sim$Y.sim; NN <- sim$N.sim
    a <- rowSums(Y); n <- rowSums(NN)
    ok <- which(pmin(a, n - a) >= params$scan_mac)
    if (length(ok) < n_keep) stop(set, "/", cp, ": only ", length(ok), " PODs pass mac; raise the 1.3 factor")
    ok <- ok[seq_len(n_keep)]
    g <- matrix(0L, n_keep, 2 * ncol(Y)); g[, c(TRUE, FALSE)] <- Y[ok, ]; g[, c(FALSE, TRUE)] <- NN[ok, ] - Y[ok, ]
    write.table(g, file.path(R(set), "pods", paste0("G.pod_", cp)), quote = FALSE, row.names = FALSE, col.names = FALSE)
    message(sprintf("[%s] %-4s POD %d SNPs (of %d simulated)", set, cp, n_keep, nrow(Y)))
  }
}
fmd_tab <- do.call(rbind, fmd_tab)
write.table(fmd_tab, file.path(bp_dir("comparisons", "files"), paste0("omega_fmd_", paste(unique(fmd_tab$set), collapse = "_"), ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(fmd_tab, digits = 3)
message("baypass_pods.R completed successfully")
