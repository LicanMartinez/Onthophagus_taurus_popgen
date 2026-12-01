# consensus_helpers.R  Shared pieces of the consensus scores (sourced, not run on its own).
#   fsc2_read()      one row per fsc2 parameter vector (bestlhoods or brent_lhoods), diploid sizes, ln L
#   fsc2_features()  fsc2 vectors -> common parameters per target (Australia, NA, NA inherited)
#   abc_features()   ABC accepted params -> common parameters per target
#   abc_traj()       ABC step trajectories; fsc2_traj() drop + exponential trajectories
#   hpd_level()      HPD level of points in a sample (Gaussian KDE, T linear, Ne log10)

gm <- function(x) exp(mean(log(x)))
Nexp <- function(N0, r, g) N0 * exp(r * g)          # fsc2: N(t) = N0 exp(r t), backward in time

fsc2_read <- function(files) {
  do.call(rbind, lapply(files, function(f) {
    # fill: a brent log cut mid-line (run still writing or killed) has a short last row; its lnL is NA, dropped by callers
    x <- read.table(f, header = TRUE, check.names = FALSE, comment.char = "", fill = TRUE)
    names(x) <- sub("\\$$", "", names(x))
    pt <- basename(dirname(dirname(dirname(f)))); tf <- as.integer(sub(".*_T", "", pt))
    data.frame(point = pt, run = basename(dirname(dirname(f))),
               TU = if ("TFU" %in% names(x)) x$TFU else tf, TA = if ("TFA" %in% names(x)) x$TFA else tf,
               NITA = x$NITA / 2, NAUS = x$NAUS / 2, NUSA = x$NUSA / 2, NBA = x$NBA / 2, NBU = x$NBU / 2,
               lnL = x$MaxEstLhood * log(10))
  }))
}

fsc2_features <- function(fr) {
  GRA <- log(fr$NBA / fr$NAUS) / fr$TA; GRU <- log(fr$NBU / fr$NUSA) / fr$TU
  rec <- function(N0, r) exp(rowMeans(log(outer(N0, rep(1, 3)) * exp(outer(r, 10:12)))))
  list("Australia" = data.frame(T = fr$TA, Ne_before = fr$NITA, Ne_after = fr$NBA, Ne_recent = rec(fr$NAUS, GRA), growth = GRA),
       "North America" = data.frame(T = fr$TU, Ne_before = Nexp(fr$NAUS, GRA, fr$TU), Ne_after = fr$NBU,
                                    Ne_recent = rec(fr$NUSA, GRU), growth = GRU),
       "North America, inherited" = data.frame(T = fr$TA, Ne_before = fr$NITA, Ne_after = fr$NBA,
                                               Ne_recent = rec(fr$NUSA, GRU), growth = NA))
}

abc_features <- function(P) {
  rs <- function(tb, Nb, N) exp(rowMeans(log(sapply(10:12, function(g) ifelse(g <= tb, N, Nb)))))
  list("Australia" = data.frame(T = P$tiA, Ne_before = P$N3, Ne_after = P$NbA, Ne_recent = rs(P$tbA, P$NbA, P$N4)),
       "North America" = data.frame(T = P$tiU, Ne_before = ifelse(P$tiU > P$tbA, P$NbA, P$N4), Ne_after = P$NbU,
                                    Ne_recent = rs(P$tbU, P$NbU, P$N5)),
       "North America, inherited" = data.frame(T = P$tiA, Ne_before = P$N3, Ne_after = P$NbA,
                                               Ne_recent = rs(P$tbU, P$NbU, P$N5)))
}

abc_traj <- function(P, gg) {    # DIYABC steps: current N to tb, Nb to ti, then the source
  aus <- function(i) ifelse(gg <= P$tbA[i], P$N4[i], ifelse(gg <= P$tiA[i], P$NbA[i], P$N3[i]))
  rbind(do.call(rbind, lapply(seq_len(nrow(P)), function(i) data.frame(invader = "Australia", id = i, g = gg, Ne = aus(i)))),
        do.call(rbind, lapply(seq_len(nrow(P)), function(i)
          data.frame(invader = "North America", id = i, g = gg,
                     Ne = ifelse(gg <= P$tbU[i], P$N5[i], ifelse(gg <= P$tiU[i], P$NbU[i], aus(i)))))))
}

fsc2_traj <- function(fr, gg) {
  GRA <- log(fr$NBA / fr$NAUS) / fr$TA; GRU <- log(fr$NBU / fr$NUSA) / fr$TU
  do.call(rbind, lapply(seq_len(nrow(fr)), function(i) {
    aus <- ifelse(gg <= fr$TA[i], Nexp(fr$NAUS[i], GRA[i], gg), fr$NITA[i])
    rbind(data.frame(invader = "Australia", id = i, g = gg, Ne = aus),
          data.frame(invader = "North America", id = i, g = gg,
                     Ne = ifelse(gg <= fr$TU[i], Nexp(fr$NUSA[i], GRU[i], gg), aus)))
  }))
}

tf_axes <- function(D) { D <- as.matrix(D); nl <- !colnames(D) %in% c("T", "growth"); D[, nl] <- log10(D[, nl]); D }
hpd_level <- function(post, pts) {   # 0 = at the mode, 1 = outside the whole sample
  X <- tf_axes(post); Y <- tf_axes(pts); mu <- colMeans(X); s <- apply(X, 2, sd)
  X <- scale(X, mu, s); Y <- scale(Y, mu, s); d <- ncol(X); n <- nrow(X)
  h <- (4 / (d + 2))^(1 / (d + 4)) * n^(-1 / (d + 4))
  dens <- function(Z) apply(Z, 1, function(z) mean(exp(-0.5 * colSums((t(X) - z)^2) / h^2)))
  fx <- dens(X); fy <- dens(Y)
  sapply(fy, function(v) mean(fx > v))
}
