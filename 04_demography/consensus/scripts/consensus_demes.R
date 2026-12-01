# consensus_demes.R  ABC and fsc2 fits with ONE Australian deme in place of Australia (PLAN D19, 2026-10-28).
#
# ABC: rejection exactly as consensus_abc_joint.R (stats scaled, PCs to 95 % variance, Euclidean distance),
#      on the per-deme scenario-4 dump (Mulatona 300616 / 300617; 25k sims, observed stats of the deme's .snp),
#      TOL 2 % -> ~500 accepted; band = 2.5 / 25 / 50 / 75 / 97.5 % of the Australian step trajectories of the
#      accepted sims inside their joint 95 % HPD (same rule as the pooled band in consensus_score.R).
# fsc2: free estimation runs (Mulatona 300606 / 300607, 32 runs per deme); near-optimal = lnL within
#      2 x the sd of the top 5 runs of the best, as the profile cut in consensus_score.R.
# A deme is skipped when its inputs are not there yet.
#
# Inputs:  files/abc_demes/S4_<deme>/{refstats_S4,statobs_S4}.txt, files/fsc2_demes/runs/<deme>/run*/OT/OT.bestlhoods
# Outputs: files/abc_demes/abc_accepted_<deme>.tsv, files/abc_demes/abc_traj_band_<deme>.tsv,
#          files/fsc2_demes/fsc2_near_<deme>.tsv  (read by consensus_score.R)
#
#   Rscript 04_demography/consensus/scripts/consensus_demes.R

source("project_tools/config.R")
source("04_demography/consensus/scripts/consensus_helpers.R")

TOL  <- 0.02
PARS <- c("T", "Ne_before", "Ne_after", "Ne_recent")
pars <- c("N1", "N2", "N3", "N4", "N5", "tbU", "NbU", "tbA", "NbA", "tiU", "tiA", "tm1", "rs", "tm2")
gg <- 1:200
adir <- file.path(dir_consensus, "abc_demes"); fdir <- file.path(dir_consensus, "fsc2_demes")

for (deme in c("Australia_East", "Australia_WestCanberra")) {
  fr_ <- file.path(adir, paste0("S4_", deme), "refstats_S4.txt")
  if (file.exists(fr_)) {
    ref <- read.table(fr_, header = TRUE, check.names = FALSE)
    obs <- read.table(file.path(adir, paste0("S4_", deme), "statobs_S4.txt"), header = TRUE, check.names = FALSE)
    stats <- intersect(setdiff(names(ref), c("scenario", pars)), names(obs))
    S  <- as.matrix(ref[, stats]); so <- as.numeric(obs[1, stats])
    ok <- apply(S, 2, function(x) all(is.finite(x)) && sd(x) > 0) & is.finite(so)
    S  <- S[, ok]; so <- so[ok]
    mu <- colMeans(S); sdv <- apply(S, 2, sd)
    pc <- prcomp(scale(S, mu, sdv))
    K  <- which(cumsum(pc$sdev^2) / sum(pc$sdev^2) >= 0.95)[1]
    zo <- predict(pc, newdata = matrix((so - mu) / sdv, nrow = 1, dimnames = list(NULL, colnames(S))))[, 1:K]
    d  <- sqrt(rowSums(sweep(pc$x[, 1:K, drop = FALSE], 2, zo)^2))
    P  <- ref[d <= quantile(d, TOL), pars]
    message(sprintf("ABC %s: %d stats, %d PCs, %d accepted of %d", deme, ncol(S), K, nrow(P), nrow(ref)))
    write.table(P, file.path(adir, paste0("abc_accepted_", deme, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    A  <- abc_features(P)[["Australia"]]
    ta <- abc_traj(P, gg); ta <- ta[ta$invader == "Australia", ]
    ta <- ta[rep(hpd_level(A[, PARS], A[, PARS]) < 0.95, each = length(gg)), ]
    band <- do.call(rbind, lapply(split(ta, ta$g), function(x) {
      q <- quantile(x$Ne, c(0.025, 0.25, 0.5, 0.75, 0.975))
      data.frame(g = x$g[1], lo = q[1], q1 = q[2], med = q[3], q3 = q[4], hi = q[5])
    }))
    write.table(band, file.path(adir, paste0("abc_traj_band_", deme, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    # which parameters the data define: 90 % width of the posterior over the prior's (log10 for sizes);
    # ~1 = the posterior is the prior, < 0.5 = informative
    lg <- function(p, x) if (grepl("^N", p)) log10(x) else x
    w90 <- function(x) diff(quantile(x, c(0.05, 0.95)))
    idf <- data.frame(deme = deme, param = pars,
                      q05 = sapply(pars, function(p) quantile(P[[p]], 0.05)), med = sapply(pars, function(p) median(P[[p]])),
                      q95 = sapply(pars, function(p) quantile(P[[p]], 0.95)),
                      width_ratio = sapply(pars, function(p) w90(lg(p, P[[p]])) / w90(lg(p, ref[[p]]))))
    idf$defined <- cut(idf$width_ratio, c(-Inf, 0.5, 0.8, Inf), c("yes", "partly", "no"))
    write.table(idf, file.path(adir, paste0("abc_identifiability_", deme, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    print(idf[, -1], digits = 3, row.names = FALSE)
  }
  fb <- Sys.glob(file.path(fdir, "runs", deme, "run*", "OT", "OT.bestlhoods"))
  if (length(fb)) {
    f <- fsc2_read(fb)
    cut <- 2 * sd(sort(f$lnL, decreasing = TRUE)[1:5])
    f$near <- f$lnL >= max(f$lnL) - cut
    message(sprintf("fsc2 %s: %d runs, %d within %.1f lnL of the best", deme, nrow(f), sum(f$near), cut))
    write.table(f, file.path(fdir, paste0("fsc2_near_", deme, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    print(f[f$near, c("TA", "TU", "NITA", "NAUS", "NBA", "lnL")], digits = 3)
  }
}
