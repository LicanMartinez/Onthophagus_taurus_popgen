# consensus_abc_joint.R  ABC joint posteriors of the founding parameters (scenario 4, R3).
#
# abcranger gives one random forest per parameter, i.e. MARGINAL posteriors only,
# so it cannot show whether founding time and founder size trade off (the ridge).
# Here the 2000 prior simulations of scenario 4 that were dumped with their full
# summary statistics (lda_prior/refstats_S4.txt) are reused for a classic
# rejection ABC, which keeps the
# parameters of each accepted simulation together.
#
# Distance: statistics scaled by their prior SD, rotated to principal components,
# first K PCs (>= 95 % of the variance), Euclidean. Tolerance 10 % (200 sims).
# Epanechnikov weights are kept in the output (not used for the plots).
# 2000 sims is coarse: the joint shapes are indicative, not a final posterior.
#
# Common axes (shared with consensus_gone_points.R), per invader:
#   T        founding time (generations before sampling): tiA / tiU
#   Ne_before  Ne of the source at T: Italy N3 for Australia; for North America
#              Australia's Ne at tiU (NbA if tiU > tbA, else N4)
#   Ne_after   founder Ne: NbA / NbU
#   Ne_10      Ne 10 generations ago: Nb if tb > 10, else the current N4 / N5
#
# Inputs:  06_simulations/abc/files/R3/lda_prior/refstats_S4.txt, R3/run/statobs.txt
# Outputs: 04_demography/consensus/files/abc_joint_accepted.tsv  (accepted sims)
#          04_demography/consensus/files/abc_joint_prior.tsv     (prior sims on the common axes)
#          04_demography/consensus/results/abc_joint_pairs.{pdf,png}
#
#   Rscript 04_demography/consensus/scripts/consensus_abc_joint.R

source("project_tools/config.R")

# 50,000-sim scenario-4 table (Serafin job 437119) when present: tolerance 1 % (500 sims);
# else the 2000 lda_prior sims at 10 % (200)
f_big <- file.path(dir_consensus, "abc_s4big", "refstats_S4.txt")
if (file.exists(f_big)) {
  ref <- read.table(f_big, header = TRUE, check.names = FALSE); TOL <- 0.01
} else {
  ref <- read.table(file.path(dir_abc, "R3/lda_prior/refstats_S4.txt"), header = TRUE, check.names = FALSE); TOL <- 0.10
}
obs <- read.table(file.path(dir_abc, "R3/run/statobs.txt"), header = TRUE, check.names = FALSE)

pars  <- c("N1", "N2", "N3", "N4", "N5", "tbU", "NbU", "tbA", "NbA", "tiU", "tiA", "tm1", "rs", "tm2")
stats <- intersect(setdiff(names(ref), c("scenario", pars)), names(obs))
S  <- as.matrix(ref[, stats]); so <- as.numeric(obs[1, stats])
ok <- apply(S, 2, function(x) all(is.finite(x)) && sd(x) > 0) & is.finite(so)
S  <- S[, ok]; so <- so[ok]
mu <- colMeans(S); sdv <- apply(S, 2, sd)
pc <- prcomp(scale(S, mu, sdv))
K  <- which(cumsum(pc$sdev^2) / sum(pc$sdev^2) >= 0.95)[1]
Z  <- pc$x[, 1:K, drop = FALSE]
zo <- predict(pc, newdata = matrix((so - mu) / sdv, nrow = 1, dimnames = list(NULL, colnames(S))))[, 1:K]
d  <- sqrt(rowSums(sweep(Z, 2, zo)^2))
h  <- quantile(d, TOL)
acc <- which(d <= h)
w   <- 1 - (d[acc] / h)^2
message(sprintf("%d stats, %d PCs, %d accepted of %d", ncol(S), K, length(acc), nrow(S)))

# No regression adjustment: tried (loclinear on logit scale) and with 200 accepted
# sims in 7 PCs it threw every parameter onto its prior bound, so plain rejection.

axes <- function(P) {
  P <- as.data.frame(P)
  rbind(
    data.frame(invader = "Australia", T = P$tiA, Ne_before = P$N3, Ne_after = P$NbA,
               Ne_10 = ifelse(P$tbA > 10, P$NbA, P$N4), tb = P$tbA),
    data.frame(invader = "North America", T = P$tiU, Ne_before = ifelse(P$tiU > P$tbA, P$NbA, P$N4),
               Ne_after = P$NbU, Ne_10 = ifelse(P$tbU > 10, P$NbU, P$N5), tb = P$tbU))
}
acc_adj <- cbind(set = "posterior", axes(ref[acc, pars]), weight = w)
prior   <- cbind(set = "prior",     axes(ref[, pars]),    weight = 1)
write.table(acc_adj, file.path(dir_consensus, "abc_joint_accepted.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(prior, file.path(dir_consensus, "abc_joint_prior.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ref[acc, pars], file.path(dir_consensus, "abc_joint_accepted_params.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)   # raw, for consensus_score.R

# sanity check against abcranger medians (R3)
est <- read.csv(file.path(dir_abc, "abc_estimates_R1R3.csv"))
est <- est[est$stage == "R3", c("param", "median", "q05", "q95")]
chk <- data.frame(param = pars, rej_median = apply(ref[acc, pars], 2, median),
                  rej_q05 = apply(ref[acc, pars], 2, quantile, 0.05), rej_q95 = apply(ref[acc, pars], 2, quantile, 0.95))
chk <- merge(chk, est, by = "param", all.x = TRUE)
write.table(chk, file.path(dir_consensus, "abc_joint_vs_abcranger.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(chk, digits = 3)

# pair plots: the ridges
set.seed(1)
long <- rbind(prior[sample(nrow(prior), min(nrow(prior), 4000)), ], acc_adj)   # prior thinned for plotting
pairs_def <- list(c("T", "Ne_after", "Founding time (gen)", "Founder Ne"),
                  c("T", "tb", "Founding time (gen)", "End of bottleneck (gen)"),
                  c("tb", "Ne_after", "End of bottleneck (gen)", "Founder Ne"),
                  c("T", "Ne_10", "Founding time (gen)", "Ne 10 gen ago"))
pl <- lapply(pairs_def, function(pp) {
  df <- data.frame(set = long$set, invader = long$invader, x = long[[pp[1]]], y = long[[pp[2]]])
  logy <- grepl("Ne", pp[2])
  g <- ggplot(df, aes(x, y)) +
    geom_point(data = df[df$set == "prior", ], colour = "grey80", size = 0.5) +
    geom_density_2d(data = df[df$set == "posterior", ], colour = "black", linewidth = 0.3, bins = 6) +
    geom_point(data = df[df$set == "posterior", ], aes(colour = invader), size = 0.8, alpha = 0.7) +
    facet_wrap(~invader, scales = "free") +
    labs(x = pp[3], y = pp[4], colour = NULL) + theme_bw(base_size = 9) + theme(legend.position = "none")
  if (logy) g <- g + scale_y_log10()
  g
})
p <- patchwork::wrap_plots(pl, ncol = 1) +
  patchwork::plot_annotation(title = sprintf("ABC scenario 4 (R3): joint posterior (rejection, %g %% of %d sims)", 100 * TOL, nrow(ref)),
                             subtitle = "grey = prior simulations")
ggsave(file.path(dir_consensus_res, "abc_joint_pairs.pdf"), p, width = 7, height = 11)
ggsave(file.path(dir_consensus_res, "abc_joint_pairs.png"), p, width = 7, height = 11, dpi = 200)
